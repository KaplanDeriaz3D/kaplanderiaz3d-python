# KaplanDeriaz3D - Hydraulic Turbine Blade Designer (Professional Edition)
# Copyright (C) 2026 Juan Fernandez Lozano
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see <https://www.gnu.org/licenses/>.


"""
KaplanDeriaz3D - Hydraulic Turbine Blade Designer (Professional Edition)
=========================================================================
Python/PySide6 + PyVista port of KaplanDeriaz3D_Airfoil_Version_Professional.m (MATLAB App Designer).

Requirements:
    pip install PySide6 pyvista pyvistaqt numpy openpyxl

Optional (STEP export as a closed B-Rep solid via OpenCASCADE):
    pip install cadquery-ocp
Without it, STEP and IGES are still exported as exact B-spline surfaces.

Compatibility note: the code is written against PySide6, but the API used
(QWidget, QGridLayout, QDoubleSpinBox, Signal/Slot, etc.) is nearly
identical in PyQt6. To port to PyQt6:
    - change 'from PySide6...' imports to 'from PyQt6...'
    - change 'Signal' to 'pyqtSignal' (no custom Signals are used here)
    - 'app.exec()' stays the same in both (PyQt6 also uses exec())

Run:
    python kaplan_deriaz3d.py
"""

import sys
import json
import datetime
import numpy as np

from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QFrame, QVBoxLayout, QHBoxLayout,
    QGridLayout, QGroupBox, QLabel, QComboBox, QDoubleSpinBox,
    QSpinBox, QPushButton, QTableWidget, QTableWidgetItem,
    QMessageBox, QFileDialog, QHeaderView, QScrollArea, QTabWidget,
    QStatusBar, QCheckBox,
)
from PySide6.QtCore import Qt, QTimer, QEvent
from PySide6.QtGui import QFont, QAction, QKeySequence, QColor

import pyvista as pv
from pyvistaqt import QtInteractor
from vtkmodules.vtkRenderingCore import vtkRenderer, vtkActor, vtkPolyDataMapper, vtkCellPicker
from vtkmodules.vtkRenderingAnnotation import vtkAnnotatedCubeActor

import openpyxl

# =============================================================================
# MATHEMATICAL CORE (no Qt dependencies)
# =============================================================================

def evaluate_interpolation(interp_type, t):
    """Evaluates the blade-angle interpolation LAW: given a normalized
    chordwise (Kaplan) or spherical-angle (Deriaz) coordinate t in [0, 1],
    returns a monotonically increasing weight in [0, 1] used to blend the
    local blade angle beta between its inlet value (beta1, at t=0) and its
    outlet value (beta2, at t=1):
        beta(t) = beta1 + (beta2 - beta1) * evaluate_interpolation(t)

    Five interpolation families are offered, each corresponding to a
    different assumed blade loading (pressure) distribution along the
    chord:
      - Cubic (Standard):  3t^2 - 2t^3.   Smooth S-curve, zero slope at
        both ends (Hermite smoothstep). Peak loading around 30-40% chord.
      - Linear (Uniform):  t.             Constant angle gradient; uniform
        loading along the whole profile.
      - Cosine (Smooth):   0.5*(1-cos(pi*t)). Ultra-smooth transition near
        both edges, minimizing localized cavitation spikes.
      - Inlet Loaded:      1-(1-t)^2.     Steeper deflection near the
        inlet; maximum loading at the leading edge.
      - Outlet Loaded:     t^2.           Steeper deflection near the
        outlet; maximum loading at the trailing edge.

    All five satisfy the two boundary conditions f(0)=0, f(1)=1 exactly,
    so beta always equals beta1 at the leading edge and beta2 at the
    trailing edge regardless of which law is selected; the choice of law
    only changes how beta transitions between those two fixed endpoints."""
    t = np.asarray(t, dtype=float)
    if interp_type == 'Cubic (Standard)':
        return 3 * (t ** 2) - 2 * (t ** 3)
    elif interp_type == 'Linear (Uniform)':
        return t
    elif interp_type == 'Cosine (Smooth)':
        return 0.5 * (1 - np.cos(np.pi * t))
    elif interp_type == 'Inlet Loaded (Attack)':
        return 1 - (1 - t) ** 2
    elif interp_type == 'Outlet Loaded (Discharge)':
        return t ** 2
    else:
        return 3 * (t ** 2) - 2 * (t ** 3)


def _kaplan_streamline(r, z1, z2, N_cuerda, omega, V_z, g, H_inf, interp_type, rot_sign):
    """Designs ONE Kaplan streamline lying on the cylinder of radius r, from
    the leading edge (z = z1) down to the trailing edge (z = z2 < z1). See
    compute_kaplan_backbone() for the physics. Returns a dict with the
    streamline coordinates, inlet/outlet blade angles, inlet/outlet
    relative velocities and chord length, or {'error': ...} if the inlet
    velocity triangle is physically impossible."""
    U = omega * r
    V_theta1 = (g * H_inf) / (omega * r)

    if V_theta1 >= U:
        return {'error': (f"Physical boundary instability at r={r:.2f} m: "
                          f"V_theta1 ({V_theta1:.2f} m/s) >= U ({U:.2f} m/s). "
                          f"Increase RPM or decrease head.")}

    beta1 = np.arctan2(V_z, (U - V_theta1))
    beta2 = np.arctan2(V_z, U)

    # Chordwise beta(z) distribution, blended from beta1 to beta2 using the
    # selected interpolation law. t is normalized on THIS streamline's own
    # axial extent [z1, z2], so the loading law always spans exactly its
    # own chord (for z1 = 0, z2 = -L_z this is the original t = |z| / L_z).
    z_vec = np.linspace(z1, z2, N_cuerda)
    t_dim = (z1 - z_vec) / (z1 - z2)
    beta_z = beta1 + (beta2 - beta1) * evaluate_interpolation(interp_type, t_dim)

    # Station-by-station integration of the circumferential twist:
    # d(theta)/dz = -cot(beta) / r, accumulated with a simple forward
    # difference between consecutive z stations.
    X = np.zeros(N_cuerda); Y = np.zeros(N_cuerda); Z = np.zeros(N_cuerda)
    theta_rel = 0.0
    for j in range(N_cuerda):
        if j > 0:
            dz = abs(z_vec[j] - z_vec[j - 1])
            theta_rel -= rot_sign * (1.0 / np.tan(beta_z[j]) / r) * dz
        X[j] = r * np.cos(theta_rel)
        Y[j] = r * np.sin(theta_rel)
        Z[j] = z_vec[j]

    chord = float(np.sum(np.sqrt(np.diff(X) ** 2 + np.diff(Y) ** 2 + np.diff(Z) ** 2)))
    return {'error': None, 'X': X, 'Y': Y, 'Z': Z,
            'beta1': beta1, 'beta2': beta2,
            'W1': float(np.hypot(V_z, U - V_theta1)), 'W2': float(np.hypot(V_z, U)),
            'chord': chord}


def compute_kaplan_backbone(RPM, Q0, Hn, g, eta_h, eta_v, eta_o, sigma_target,
                             interp_type, rot_sign, N_radios, N_cuerda,
                             R_hub, R_tip, L_z,
                             le_shaping=False, dz_le_hub=0.0, dz_le_tip=0.0, le_law='Linear',
                             te_shaping=False, dz_te_hub=0.0, dz_te_tip=0.0, te_law='Linear'):
    """Axial (Kaplan) hydrodynamic model: derives and integrates the blade
    mean-surface backbone directly from the turbomachinery Euler equation,
    assuming an infinite number of zero-thickness blades (the classic
    textbook idealization that perfectly guides the flow with no slip and
    no blockage).

    PHYSICS, step by step, at each radial station r in [R_hub, R_tip]:
      1. Peripheral (blade) speed: U = omega * r.
      2. Required inlet tangential velocity, from the Euler equation with
         zero exit swirl (V_theta2 = 0) and infinite blades:
             V_theta1 = g * H_inf / (omega * r)
         (H_inf = Hn * eta_h is the hydraulic-efficiency-corrected head).
         If V_theta1 would reach or exceed U, the velocity triangle is
         physically impossible (the blade would need to turn the flow
         backward relative to its own motion) - this is reported as an
         error rather than silently producing an invalid geometry.
      3. Meridional (through-flow) velocity from continuity, assumed
         uniform across the annulus: V_z = Q_real / Area_paso.
      4. Inlet/outlet blade angles beta1, beta2 (measured from the
         tangential direction) from the velocity triangle:
             beta1 = atan2(V_z, U - V_theta1)
             beta2 = atan2(V_z, U)             (V_theta2 = 0 by design)
      5. The chordwise beta(z) distribution is obtained by blending beta1
         and beta2 through evaluate_interpolation() using the user-selected
         law (cubic, linear, cosine, inlet- or outlet-loaded).
      6. The backbone itself is built by integrating the blade differential
         equation station by station along z, using the geometric relation
         between the blade angle and the local rate of circumferential
         twist: d(theta)/dz = -cot(beta(z)) / r. Each streamline lives on
         its own cylinder of constant radius r (this is what "axial flow"
         means geometrically), so only theta (not r) evolves along it.

    SWEPT EDGES (le_shaping / te_shaping): the axial position of the
    leading edge (nominally z = 0) and/or of the trailing edge (nominally
    z = -L_z) may vary along the span, the axial-machine analogue of the
    Deriaz variable gamma1 / gamma2:
        z_edge(s) = z_nominal - [dz_hub + (dz_tip - dz_hub) * w(s)]
    with s = (r - R_hub)/(R_tip - R_hub), w(s) from te_span_weight() and
    the offsets measured POSITIVE DOWNSTREAM (towards -z). Every
    streamline still has zero exit swirl at its OWN trailing edge, so its
    design work is g*H_inf, and the design W1 / W2 do not depend on z: only
    the chords, the blade count and the wetted area change.
    LIMITATION (inside the blade row): with staggered edges, on a plane
    z = const inside the staggered band some streamlines have already
    extracted all their energy while others have not, so r*V_theta and the
    total head vary from hub to tip. Radial equilibrium,
        V_z dV_z/dr = (U - V_theta)/r * d(r*V_theta)/dr,
    then requires a NON-uniform V_z there, whereas each streamline is
    designed here with the uniform V_z of the unswept blade (no spanwise
    coupling). The real flow redistributes spanwise in that band (small
    incidence / deviation errors, secondary flows); the error grows with
    the stagger. Unswept blades (same loading fraction on every z plane)
    are fully consistent.

    After the backbone is built, the reference chord length is measured at
    the mean hydraulic radius R_m = sqrt((R_tip^2 + R_hub^2) / 2), and the
    optimal blade count Z is derived from a target chord-to-pitch ratio
    (solidity), clamped to a sensible [3, 12] range.

    Returns a dict with the full backbone (X_mid, Y_mid, Z_mid on a
    (N_cuerda x N_radios) grid), the inlet/outlet angle vectors, the
    solidity-derived blade count, and the summary hydraulic quantities
    used elsewhere in the app. On any physical infeasibility, returns
    {'error': <message>} instead."""
    if R_hub >= R_tip:
        return {'error': 'Geometric bounds error: R_hub must be smaller than R_tip.'}

    eta_t = eta_h * eta_v * eta_o
    omega = (2 * np.pi * RPM) / 60.0
    Q_real = Q0 * eta_v
    H_inf = Hn * eta_h
    nq = RPM * np.sqrt(Q0) / ((g * Hn) ** 0.75)

    R_m = np.sqrt((R_tip ** 2 + R_hub ** 2) / 2.0)
    r_vec = np.linspace(R_hub, R_tip, N_radios)
    s_span = (r_vec - R_hub) / (R_tip - R_hub)
    Area_paso = np.pi * (R_tip ** 2 - R_hub ** 2)
    V_z = Q_real / Area_paso

    # Axial position of the leading and trailing edge of every streamline
    # (z = 0 and z = -L_z unless the swept edges are enabled).
    if le_shaping:
        z_le_vec = 0.0 - (dz_le_hub + (dz_le_tip - dz_le_hub) * te_span_weight(le_law, s_span))
    else:
        z_le_vec = np.zeros(N_radios)
    if te_shaping:
        z_te_vec = -L_z - (dz_te_hub + (dz_te_tip - dz_te_hub) * te_span_weight(te_law, s_span))
    else:
        z_te_vec = np.full(N_radios, -L_z)
    min_extent = KAPLAN_MIN_AXIAL_FRACTION * L_z
    if np.min(z_le_vec - z_te_vec) < min_extent:
        k = int(np.argmin(z_le_vec - z_te_vec))
        return {'error': (
            f"Swept edge error: the blade must keep an axial extent (leading edge z minus trailing "
            f"edge z) of at least {100 * KAPLAN_MIN_AXIAL_FRACTION:.0f}% of L_z ({min_extent:.3f} m) "
            f"on every streamline, but at r = {r_vec[k]:.3f} m it is "
            f"{z_le_vec[k] - z_te_vec[k]:.3f} m (z_LE = {z_le_vec[k]:.3f} m, "
            f"z_TE = {z_te_vec[k]:.3f} m). Reduce the leading/trailing edge offsets.")}

    X_mid = np.zeros((N_cuerda, N_radios))
    Y_mid = np.zeros((N_cuerda, N_radios))
    Z_mid = np.zeros((N_cuerda, N_radios))
    b1_vec = np.zeros(N_radios)
    b2_vec = np.zeros(N_radios)
    W1_vec = np.zeros(N_radios)
    W2_vec = np.zeros(N_radios)
    chord_vec = np.zeros(N_radios)

    # Integrate one streamline (fixed radius r) at a time, from its leading
    # edge (z = z_le, theta = 0) to its trailing edge (z = z_te).
    for i in range(N_radios):
        sl = _kaplan_streamline(r_vec[i], z_le_vec[i], z_te_vec[i], N_cuerda, omega, V_z,
                                g, H_inf, interp_type, rot_sign)
        if sl['error'] is not None:
            return {'error': sl['error']}
        X_mid[:, i], Y_mid[:, i], Z_mid[:, i] = sl['X'], sl['Y'], sl['Z']
        b1_vec[i] = np.degrees(sl['beta1'])
        b2_vec[i] = np.degrees(sl['beta2'])
        W1_vec[i], W2_vec[i], chord_vec[i] = sl['W1'], sl['W2'], sl['chord']

    # Hub chord of the UNSWEPT design: the blade's absolute thickness is
    # referred to it, so the swept edges change only the planform and not
    # the metal thickness (see build_solid_blade's t_ref_chord).
    if le_shaping or te_shaping:
        c_hub_nominal = _kaplan_streamline(R_hub, 0.0, -L_z, N_cuerda, omega, V_z, g, H_inf,
                                           interp_type, rot_sign)['chord']
    else:
        c_hub_nominal = chord_vec[0]

    # Reference chord length, measured at the mean hydraulic radius, used
    # both to report a representative chord and to derive the blade count.
    idx_mid = int(np.argmin(np.abs(r_vec - R_m)))
    dx = np.diff(X_mid[:, idx_mid])
    dy = np.diff(Y_mid[:, idx_mid])
    dz = np.diff(Z_mid[:, idx_mid])
    L_chord_reference = float(np.sum(np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)))

    # Blade count from a target solidity (chord-to-pitch ratio) at the
    # mean radius: pitch = (2*pi*R_m) / Z, so Z = (2*pi*R_m) / (chord/sigma).
    Z_optimo = int(max(3, min(round((2 * np.pi * R_m) / (L_chord_reference / sigma_target)), 12)))

    R_color = np.tile(r_vec, (N_cuerda, 1))

    return {
        'error': None,
        'X_mid': X_mid, 'Y_mid': Y_mid, 'Z_mid': Z_mid,
        'b1_vec': b1_vec, 'b2_vec': b2_vec,
        'R_color': R_color, 'radius_vec': r_vec,
        'Z_optimo': Z_optimo, 'L_chord_reference': L_chord_reference,
        'rm_label': 'Mean Hydraulic Radius (R_m)', 'rm_val': f'{R_m:.3f} m',
        'eta_t': eta_t, 'omega': omega, 'Q_real': Q_real, 'H_inf': H_inf, 'nq': nq,
        'hub_radius': R_hub, 'tip_radius': R_tip, 'L_z': L_z,
        'z_le_vec': z_le_vec, 'z_te_vec': z_te_vec,
        'le_shaping': bool(le_shaping), 'te_shaping': bool(te_shaping),
        'W1_vec': W1_vec, 'W2_vec': W2_vec, 'chord_vec': chord_vec,
        'c_hub_nominal': float(c_hub_nominal),
    }


# Spanwise distribution laws for the swept leading / trailing edges (Deriaz:
# variable gamma1 / gamma2; Kaplan: variable leading / trailing edge z). Each maps the normalized span s in [0, 1] (0 = hub
# sphere Re_int, 1 = shroud sphere Re_ext) to a weight w(s) in [0, 1], with
# w(0) = 0 and w(1) = 1, used as
#     gamma2(s) = gamma2_hub + (gamma2_tip - gamma2_hub) * w(s)
TE_SPAN_LAWS = ('Linear', 'Cosine (Smooth)', 'Hub-Concentrated', 'Tip-Concentrated')

# Kinematic viscosity of water at 20 degC (m^2/s), used only to report the
# chord Reynolds number in the results table.
NU_WATER_20C = 1.0e-6

# Relative radial gap between the blade tips and the semi-transparent outer
# casing drawn in the 3D viewer (display only; geometry and export unchanged).
CASING_CLEARANCE = 0.003

# Minimum axial extent of any Kaplan streamline (leading edge z minus
# trailing edge z), as a fraction of the nominal axial length L_z, accepted
# when the swept edges are enabled.
KAPLAN_MIN_AXIAL_FRACTION = 0.05

# Results-table / 3D-viewport sizing (pixels): the viewports are kept square
# while the table keeps at least TABLE_MIN_HEIGHT.
TABLE_MIN_HEIGHT = 165
RENDER_MIN_HEIGHT = 320


def te_span_weight(law, s):
    """Spanwise weight w(s) of the swept trailing-edge line (see
    TE_SPAN_LAWS). All laws satisfy w(0)=0 and w(1)=1 exactly, so the hub
    and tip outlet angles are always the ones the user typed; the law only
    changes how the trailing-edge line bends between them:
      - Linear:           w = s. Straight blend in gamma.
      - Cosine (Smooth):  w = 0.5*(1 - cos(pi*s)). Zero slope at hub and
        tip, so the trailing edge meets both walls perpendicularly in the
        (Re, gamma) map.
      - Hub-Concentrated: w = 1 - (1 - s)^2. Most of the change happens
        near the hub; the outer span stays close to the tip value.
      - Tip-Concentrated: w = s^2. Most of the change happens near the tip;
        the inner span stays close to the hub value."""
    s = np.asarray(s, dtype=float)
    if law == 'Cosine (Smooth)':
        return 0.5 * (1 - np.cos(np.pi * s))
    if law == 'Hub-Concentrated':
        return 1 - (1 - s) ** 2
    if law == 'Tip-Concentrated':
        return s ** 2
    return s


def _deriaz_streamline(Re, gamma1, gamma2, N_cuerda, omega, Q_real, g, H_inf,
                       Re_int, Re_ext, interp_type, rot_sign):
    """Designs ONE Deriaz streamline lying on the sphere of radius Re, from
    the leading edge (gamma1) to the trailing edge (gamma2). See
    compute_deriaz_backbone() for the physics. Returns a dict with the
    streamline coordinates, inlet/outlet blade angles and outlet relative
    velocity, or {'error': ...} if the inlet velocity triangle is
    physically impossible."""
    rc1 = Re * np.cos(gamma1)
    U1 = omega * rc1
    Vm1 = Q_real / (2 * np.pi * Re * np.cos(gamma1) * (Re_ext - Re_int))
    Vtheta1 = (g * H_inf) / U1

    if Vtheta1 >= U1:
        return {'error': (f"Physical boundary instability at Re={Re:.2f} m: "
                          f"V_theta1 ({Vtheta1:.2f} m/s) >= U1 ({U1:.2f} m/s). "
                          f"Increase RPM or decrease head.")}

    beta1 = np.arctan2(Vm1, (U1 - Vtheta1))
    rc2 = Re * np.cos(gamma2)
    U2 = omega * rc2
    Vm2 = Q_real / (2 * np.pi * Re * np.cos(gamma2) * (Re_ext - Re_int))
    beta2 = np.arctan2(Vm2, U2)

    # Chordwise (gamma-wise) beta distribution, blended from beta1 to
    # beta2 using the selected interpolation law. t is normalized on THIS
    # streamline's own [gamma1, gamma2] range, so the loading law always
    # spans exactly the streamline's own chord.
    gamma_vec = np.linspace(gamma1, gamma2, N_cuerda)
    t = (gamma_vec - gamma1) / (gamma2 - gamma1)
    beta_gamma = beta1 + (beta2 - beta1) * evaluate_interpolation(interp_type, t)

    # Station-by-station integration of the circumferential twist:
    # d(theta)/d(gamma) = -cot(beta) / cos(gamma), the spherical
    # analogue of the Kaplan cylindrical integration.
    X = np.zeros(N_cuerda); Y = np.zeros(N_cuerda); Z = np.zeros(N_cuerda)
    RC = np.zeros(N_cuerda)
    theta_rel = 0.0
    for j in range(N_cuerda):
        gamma_actual = gamma_vec[j]
        if j > 0:
            d_gamma = gamma_vec[j] - gamma_vec[j - 1]
            theta_rel -= rot_sign * (1.0 / np.tan(beta_gamma[j]) / np.cos(gamma_actual)) * d_gamma
        rc_local = Re * np.cos(gamma_actual)
        X[j] = rc_local * np.cos(theta_rel)
        Y[j] = rc_local * np.sin(theta_rel)
        Z[j] = -Re * np.sin(gamma_actual)
        RC[j] = rc_local

    chord = float(np.sum(np.sqrt(np.diff(X) ** 2 + np.diff(Y) ** 2 + np.diff(Z) ** 2)))
    return {'error': None, 'X': X, 'Y': Y, 'Z': Z, 'RC': RC,
            'beta1': beta1, 'beta2': beta2,
            'W1': float(np.hypot(Vm1, U1 - Vtheta1)), 'W2': float(np.hypot(Vm2, U2)),
            'chord': chord}


def compute_deriaz_backbone(RPM, Q0, Hn, g, eta_h, eta_v, eta_o, sigma_target,
                             interp_type, rot_sign, N_radios, N_cuerda,
                             Re_int, Re_ext, gamma1_deg, gamma2_deg,
                             te_shaping=False, d_gamma2_hub=0.0, d_gamma2_tip=0.0,
                             te_law='Linear',
                             le_shaping=False, d_gamma1_hub=0.0, d_gamma1_tip=0.0,
                             le_law='Linear'):
    """Diagonal (Deriaz) hydrodynamic model: the same Euler-equation-based
    approach as compute_kaplan_backbone() above, adapted to the diagonal
    (spherical) flow geometry that gives the Deriaz turbine its double-
    regulation capability.

    KEY GEOMETRIC DIFFERENCE FROM KAPLAN: instead of streamlines living on
    cylinders of constant radius, Deriaz streamlines live on SPHERES of
    constant radius Re (the mean spherical hub/casing radii). Each
    streamline is parametrized by the cone angle gamma, sweeping from
    gamma1 (leading edge) to gamma2 (trailing edge); the projected
    cylindrical radius at any point along a streamline is
    rc(gamma) = Re * cos(gamma), which is what actually enters the
    peripheral-speed and blade-angle formulas below (this is the direct
    analogue of "r" in the Kaplan case, but it now varies along the
    streamline instead of staying constant).

    PHYSICS, at each spherical radius Re in [Re_int, Re_ext]:
      1. Inlet/outlet projected radii and peripheral speeds:
             rc1 = Re*cos(gamma1),  U1 = omega*rc1
             rc2 = Re*cos(gamma2),  U2 = omega*rc2
      2. Meridional velocity from continuity through the spherical annulus
         cross-section, evaluated at inlet and outlet respectively.
         Vm = Q / (2*pi*Re*cos(gamma)*(Re_ext - Re_int)) carries exactly Q
         through EVERY cone gamma = const (the potential flow between two
         concentric spheres). With unswept edges every cone carries the
         same loading fraction (same r*V_theta and total head on it), so
         this Vm is consistent with meridional equilibrium inside the
         whole blade row.
      3. Required inlet tangential velocity from the Euler equation with
         zero exit swirl: V_theta1 = g*H_inf / U1 (same physical
         infeasibility check as Kaplan if this would reach or exceed U1).
      4. Blade angles from the velocity triangle at each end, and the
         chordwise beta(gamma) distribution obtained the same way as
         Kaplan, via evaluate_interpolation().
      5. The backbone is integrated station by station along gamma
         (instead of along z), using
         d(theta)/d(gamma) = -cot(beta(gamma)) / cos(gamma), the spherical
         analogue of the Kaplan cylindrical integration.

    SWEPT TRAILING EDGE (te_shaping=True): the outlet cone angle may vary
    along the span instead of being the same gamma2 on every sphere:
        gamma2(s) = gamma2_hub + (gamma2_tip - gamma2_hub) * w(s)
        gamma2_hub = gamma2_deg + d_gamma2_hub
        gamma2_tip = gamma2_deg + d_gamma2_tip
    with s = (Re - Re_int)/(Re_ext - Re_int) and w(s) from te_span_weight().
    Every streamline is still designed with zero exit swirl at its OWN
    trailing edge, so its design work is g*H_inf.

    SWEPT LEADING EDGE (le_shaping=True): the same idea applied to the
    inlet cone angle, gamma1(s) = gamma1_hub + (gamma1_tip - gamma1_hub)
    * w(s). The inlet swirl is the free vortex rc*V_theta1 = g*H_inf/omega
    left by the distributor; the inlet triangle (U1, Vm1, V_theta1, beta1,
    W1) is evaluated at each streamline's own leading-edge point.

    LIMITATION (inside the blade row): with swept edges, on a cone
    gamma = const inside the staggered band some streamlines have already
    extracted all their energy (or not started yet) while others have not,
    so r*V_theta and the total head vary across the cone. Meridional
    equilibrium then requires a non-uniform Vm there, whereas every
    streamline is designed here with the unswept potential Vm (no spanwise
    coupling). The real flow redistributes spanwise in that band (small
    incidence / deviation errors, secondary flows); the error grows with
    the stagger.

    After the backbone is built, the reference chord and blade count are
    derived the same way as Kaplan, but evaluated at the log-mean
    spherical radius Re_mean = (Re_ext - Re_int) / ln(Re_ext / Re_int),
    which is the natural mean radius for a domain where the relevant
    circumference scales with cos(gamma)*Re rather than a constant r.

    Returns the same kind of result dict as compute_kaplan_backbone(),
    with Deriaz-specific fields (Re_int, Re_ext, gamma1, gamma2,
    gamma1_vec, gamma2_vec, ...) added and 'R_color'/'radius_vec' populated with the
    projected cylindrical radius field, used for the radius-based colour
    mapping in the 3D viewer."""
    if Re_int >= Re_ext or gamma1_deg >= gamma2_deg:
        return {'error': 'Geometric bounds error: check spherical radii or slope angle bounds.'}

    eta_t = eta_h * eta_v * eta_o
    omega = (2 * np.pi * RPM) / 60.0
    Q_real = Q0 * eta_v
    H_inf = Hn * eta_h
    nq = RPM * np.sqrt(Q0) / ((g * Hn) ** 0.75)

    gamma1 = np.radians(gamma1_deg)
    gamma2 = np.radians(gamma2_deg)
    Re_medio = (Re_ext - Re_int) / np.log(Re_ext / Re_int)

    Re_vec = np.linspace(Re_int, Re_ext, N_radios)
    s_span = (Re_vec - Re_int) / (Re_ext - Re_int)

    # Inlet / outlet cone angle of every streamline (constant unless the
    # swept leading / trailing edge is enabled).
    if le_shaping:
        g1_hub_deg = gamma1_deg + d_gamma1_hub
        g1_tip_deg = gamma1_deg + d_gamma1_tip
        gamma1_vec_deg = g1_hub_deg + (g1_tip_deg - g1_hub_deg) * te_span_weight(le_law, s_span)
    else:
        gamma1_vec_deg = np.full(N_radios, float(gamma1_deg))
    if te_shaping:
        g2_hub_deg = gamma2_deg + d_gamma2_hub
        g2_tip_deg = gamma2_deg + d_gamma2_tip
        gamma2_vec_deg = g2_hub_deg + (g2_tip_deg - g2_hub_deg) * te_span_weight(te_law, s_span)
    else:
        gamma2_vec_deg = np.full(N_radios, float(gamma2_deg))
    if le_shaping or te_shaping:
        span_deg = gamma2_vec_deg - gamma1_vec_deg
        if (np.min(gamma1_vec_deg) < 0.0 or np.max(gamma2_vec_deg) > 89.0
                or np.min(span_deg) <= 1.0):
            k = int(np.argmin(span_deg))
            return {'error': (
                f"Swept edge error: on every streamline the cone angles must satisfy "
                f"0 <= gamma1 < gamma2 - 1 deg and gamma2 <= 89 deg, but gamma1 ranges from "
                f"{np.min(gamma1_vec_deg):.1f} to {np.max(gamma1_vec_deg):.1f} deg, gamma2 from "
                f"{np.min(gamma2_vec_deg):.1f} to {np.max(gamma2_vec_deg):.1f} deg, and the "
                f"narrowest streamline (Re = {Re_vec[k]:.3f} m) spans only "
                f"{span_deg[k]:.1f} deg ({gamma1_vec_deg[k]:.1f} to {gamma2_vec_deg[k]:.1f}). "
                f"Reduce the leading/trailing edge offsets.")}
    gamma1_vec = np.radians(gamma1_vec_deg)
    gamma2_vec = np.radians(gamma2_vec_deg)

    X_mid = np.zeros((N_cuerda, N_radios))
    Y_mid = np.zeros((N_cuerda, N_radios))
    Z_mid = np.zeros((N_cuerda, N_radios))
    RC_surf = np.zeros((N_cuerda, N_radios))
    b1_vec = np.zeros(N_radios)
    b2_vec = np.zeros(N_radios)
    W1_vec = np.zeros(N_radios)
    W2_vec = np.zeros(N_radios)
    chord_vec = np.zeros(N_radios)

    # Integrate one streamline (fixed spherical radius Re) at a time, from
    # its leading edge (gamma=gamma1_vec[i], theta=0) to its trailing edge
    # (gamma=gamma2_vec[i]).
    for i in range(N_radios):
        sl = _deriaz_streamline(Re_vec[i], gamma1_vec[i], gamma2_vec[i], N_cuerda, omega, Q_real,
                                g, H_inf, Re_int, Re_ext, interp_type, rot_sign)
        if sl['error'] is not None:
            return {'error': sl['error']}
        X_mid[:, i], Y_mid[:, i], Z_mid[:, i], RC_surf[:, i] = sl['X'], sl['Y'], sl['Z'], sl['RC']
        b1_vec[i] = np.degrees(sl['beta1'])
        b2_vec[i] = np.degrees(sl['beta2'])
        W1_vec[i] = sl['W1']
        W2_vec[i] = sl['W2']
        chord_vec[i] = sl['chord']

    # Hub chord of the UNSWEPT design (constant gamma1 and gamma2). The
    # blade's absolute thickness is referred to this chord, so enabling the
    # swept edges changes only the blade planform and not its metal
    # thickness (otherwise a longer hub chord would silently thicken the
    # whole blade, tip included).
    if te_shaping or le_shaping:
        c_hub_nominal = _deriaz_streamline(Re_int, gamma1, gamma2, N_cuerda, omega, Q_real, g,
                                           H_inf, Re_int, Re_ext, interp_type, rot_sign)['chord']
    else:
        c_hub_nominal = chord_vec[0]

    # Reference chord length and blade count, evaluated at the log-mean
    # spherical radius (see the function docstring for why this specific
    # mean is the natural one here).
    idx_mid = int(np.argmin(np.abs(Re_vec - Re_medio)))
    L_chord_reference = float(chord_vec[idx_mid])

    rc_promedio_medio = float(np.mean(RC_surf[:, idx_mid]))
    Z_optimo = int(max(4, min(round((2 * np.pi * rc_promedio_medio) / (L_chord_reference / sigma_target)), 12)))

    return {
        'error': None,
        'X_mid': X_mid, 'Y_mid': Y_mid, 'Z_mid': Z_mid,
        'b1_vec': b1_vec, 'b2_vec': b2_vec,
        'R_color': RC_surf, 'radius_vec': Re_vec,
        'Z_optimo': Z_optimo,
        'L_chord_reference': L_chord_reference,
        'rm_label': 'Mean Spherical Radius (Re_mean)', 'rm_val': f'{Re_medio:.3f} m',
        'eta_t': eta_t, 'omega': omega, 'Q_real': Q_real, 'H_inf': H_inf, 'nq': nq,
        'Re_int': Re_int, 'Re_ext': Re_ext, 'gamma1': gamma1, 'gamma2': gamma2,
        'gamma1_vec': gamma1_vec, 'gamma2_vec': gamma2_vec,
        'te_shaping': bool(te_shaping), 'le_shaping': bool(le_shaping),
        'W1_vec': W1_vec, 'W2_vec': W2_vec, 'chord_vec': chord_vec, 'c_hub_nominal': float(c_hub_nominal),
    }


def generate_hydro_profile(profile_type, n_points, t_c_base, i_radio, N_radios,
                            hub_to_tip_ratio, m_hub=2.0, p_hub=4.0, m_tip=0.0, p_tip=4.0):
    """Generates the 2D hydrofoil camber (yc) and thickness (yt) distributions,
    as functions of normalized chordwise position x_norm in [0, 1], for a
    single radial station i_radio (out of N_radios total stations).

    The relative thickness t/c is tapered linearly from t_c_base at the hub
    (r_star=0) down to t_c_base*hub_to_tip_ratio at the tip (r_star=1), and
    an analogous (1-r_star)^1.5 factor tapers camber-based profiles toward
    the tip. Five profile families are supported, matching the options
    exposed in the GUI:
      - NACA 00XX (Standard Symmetric): classic 4-digit NACA thickness
        formula, zero camber (yc=0).
      - Reversible Hydrofoil (Pump-Turbine): symmetric elliptical thickness
        (yt = t_c*sqrt(x*(1-x))), zero camber - suited to bidirectional
        (pump/turbine) flow.
      - Anti-Cavitation (Flat Pressure): forward-loaded thickness profile
        (yt = 2.6896*t_c*x*(1-x)^1.5) with camber derived from half the
        thickness distribution, aimed at flattening the pressure-side
        pressure distribution to mitigate cavitation.
      - Low-Torque S-Camber: an S-shaped camber line (cubic in x, changing
        sign) combined with standard NACA thickness, intended to reduce
        the net pitching torque on the blade actuation mechanism.
      - Customized (4-Digit NACA Series): user-specified NACA camber
        parameters (max camber m, its chordwise position p) at hub and
        tip, linearly blended across the span via the same tip-taper
        factor, with standard NACA thickness.

    Returns (yc, yt): two n_points-long arrays giving the camber line and
    half-thickness distribution at this radial station, both already
    scaled to physical units (not normalized by chord)."""
    x_norm = np.linspace(0.0, 1.0, n_points)
    r_star = (i_radio / (N_radios - 1)) if N_radios > 1 else 0.0

    t_c = t_c_base * (1 - (1 - hub_to_tip_ratio) * r_star)
    m_factor = (1 - r_star) ** 1.5

    naca_thickness = (t_c / 0.2) * (0.2969 * np.sqrt(x_norm) - 0.1260 * x_norm
                                     - 0.3516 * x_norm ** 2 + 0.2843 * x_norm ** 3
                                     - 0.1015 * x_norm ** 4)

    if 'Reversible Hydrofoil' in profile_type:
        yc = np.zeros_like(x_norm)
        yt = t_c * np.sqrt(np.clip(x_norm * (1 - x_norm), 0, None))

    elif 'Anti-Cavitation' in profile_type:
        yt = (2.6896 * t_c) * x_norm * (1 - x_norm) ** 1.5
        yc = (yt / 2) * m_factor

    elif 'Low-Torque S-Camber' in profile_type:
        yc = 0.8 * x_norm * (1 - x_norm) * (0.5 - x_norm) * m_factor
        yt = naca_thickness

    elif 'Customized' in profile_type:
        m_hub_val = m_hub / 100.0
        p_hub_val = p_hub / 10.0
        m_tip_val = m_tip / 100.0
        p_tip_val = p_tip / 10.0

        m = m_tip_val + (m_hub_val - m_tip_val) * m_factor
        p = p_tip_val + (p_hub_val - p_tip_val) * m_factor
        p = max(p, 0.05)

        yc = np.zeros_like(x_norm)
        if abs(m) > 0:
            front = x_norm < p
            yc[front] = (m / p ** 2) * (2 * p * x_norm[front] - x_norm[front] ** 2)
            back = ~front
            yc[back] = (m / (1 - p) ** 2) * ((1 - 2 * p) + 2 * p * x_norm[back] - x_norm[back] ** 2)
        yt = naca_thickness

    else:  # 'NACA 00XX (Standard Symmetric)' / default fallback
        yc = np.zeros_like(x_norm)
        yt = naca_thickness

    return yc, yt


def compute_surface_normals(X, Y, Z):
    """Classic full surface-normal computation: cross(Tu, Tv) of the two
    parametric tangent directions, normalized to unit length.

    NOT USED ELSEWHERE IN THIS FILE - kept for reference only. This was
    the ORIGINAL method used to offset the blade thickness away from the
    mean surface, and it has a known geometric flaw: it mixes the
    chordwise curvature of the profile with the blade's spanwise twist
    rate between radial stations, which makes a solid blade generated
    this way visibly "lean sideways" as its thickness increases (the
    twist component grows proportionally with thickness). It was
    superseded by compute_thickness_direction() below, which instead
    builds a direction confined to the local chord/circumferential plane
    and does not exhibit this artifact."""
    dXdu, dXdv = np.gradient(X)
    dYdu, dYdv = np.gradient(Y)
    dZdu, dZdv = np.gradient(Z)

    Tu = np.stack([dXdu, dYdu, dZdu], axis=-1)
    Tv = np.stack([dXdv, dYdv, dZdv], axis=-1)

    N = np.cross(Tu, Tv)
    norm = np.linalg.norm(N, axis=-1, keepdims=True)
    norm[norm == 0] = 1.0
    N = N / norm

    return N[..., 0], N[..., 1], N[..., 2]


def compute_thickness_direction(X, Y, Z):
    """
    Thickness direction used to offset the extrados/intrados away from the
    mean surface.

    Instead of using the FULL normal of the mean surface (cross(Tu, Tv),
    which mixes chordwise curvature with the blade's twist rate between
    radial stations), a direction is built that lives within the local
    section plane (chord + circumferential), matching how 2D airfoil
    sections are classically defined when stacked along radial stations.
    This prevents the thickness from "dragging" a twist component that
    grows proportionally with thickness and makes the blade appear to lean
    sideways (no longer parallel to the inner surface) as it gets thicker -
    the unwanted effect observed with thick profiles.

    Only affects how the SOLID (extrados/intrados) is generated from the
    mean surface; the mean surface itself (backbone) is not modified.
    """
    dXdu, dXdv = np.gradient(X)
    dYdu, dYdv = np.gradient(Y)
    dZdu, dZdv = np.gradient(Z)

    Tu = np.stack([dXdu, dYdu, dZdu], axis=-1)   # tangent along the chord
    Tv = np.stack([dXdv, dYdv, dZdv], axis=-1)   # tangent along the radius/span

    def _normalize(V):
        n = np.linalg.norm(V, axis=-1, keepdims=True)
        n = np.where(n == 0, 1.0, n)
        return V / n

    Tu_hat = _normalize(Tu)

    # Local circumferential direction (tangent to the circle of radius
    # sqrt(X^2+Y^2) centered on the Z axis) - valid for both axial
    # (Kaplan) and conical (Deriaz) geometry, since both are surfaces
    # of revolution about the Z axis.
    r_cyl = np.sqrt(X ** 2 + Y ** 2)
    r_safe = np.where(r_cyl < 1e-9, 1.0, r_cyl)
    e_theta = np.stack([-Y / r_safe, X / r_safe, np.zeros_like(X)], axis=-1)

    dot = np.sum(e_theta * Tu_hat, axis=-1, keepdims=True)
    N = e_theta - dot * Tu_hat
    N_norm = np.linalg.norm(N, axis=-1, keepdims=True)

    # Fall back to the classic surface normal in the degenerate case
    # where e_theta ends up nearly parallel to the chordwise tangent.
    fallback = _normalize(np.cross(Tu, Tv))
    degenerate = N_norm < 1e-6
    N_safe = N / np.where(N_norm == 0, 1.0, N_norm)
    N_final = np.where(degenerate, fallback, N_safe)

    return N_final[..., 0], N_final[..., 1], N_final[..., 2]


def offset_on_streamsurface(P, N, d, streamsurface):
    """Offsets the points P (n x 3) by the signed distances d (n,) in the
    tangent directions N (n x 3), measuring d as an ARC LENGTH along the
    streamline's own surface of revolution instead of along a straight line:
      - 'cylinder' (Kaplan): helical move on the cylinder r = const,
      - 'sphere'   (Deriaz): great-circle move on the sphere |P| = const,
      - None: plain straight-line offset P + d*N.
    A straight tangent offset of length d leaves a surface of radius R by
    about d^2 / (2R), which visibly lifts thick blades off the hub/shroud;
    the arc-length offset keeps the extrados/intrados exactly on the
    streamsurface for any thickness."""
    d = d[:, None]
    if streamsurface == 'sphere':
        R = np.linalg.norm(P, axis=1, keepdims=True)
        u = P / R
        Nt = N - np.sum(N * u, axis=1, keepdims=True) * u    # exact tangent
        Nt /= np.linalg.norm(Nt, axis=1, keepdims=True)
        ang = d / R
        return np.cos(ang) * P + R * np.sin(ang) * Nt
    if streamsurface == 'cylinder':
        r = np.hypot(P[:, 0], P[:, 1])[:, None]
        theta = np.arctan2(P[:, 1], P[:, 0])[:, None]
        e_t = np.column_stack([-np.sin(theta[:, 0]), np.cos(theta[:, 0]), np.zeros(len(P))])
        a = np.sum(N * e_t, axis=1, keepdims=True)           # circumferential part
        b = N[:, 2:3]                                         # axial part
        s = np.hypot(a, b)
        a, b = a / s, b / s
        th = theta + d * a / r
        return np.column_stack([r[:, 0] * np.cos(th[:, 0]), r[:, 0] * np.sin(th[:, 0]),
                                P[:, 2] + d[:, 0] * b[:, 0]])
    return P + d * N


def build_solid_blade(X_mid, Y_mid, Z_mid, profile_type, t_rel_input,
                       N_cuerda, N_radios, hub_to_tip_ratio,
                       m_hub=2.0, p_hub=4.0, m_tip=0.0, p_tip=4.0, streamsurface=None,
                       t_ref_chord=None):
    """Thickens the 2D mean-surface backbone (X_mid, Y_mid, Z_mid) into a
    3D solid blade by offsetting an extrados (pressure side) and an
    intrados (suction side) surface away from it, along the local
    thickness direction returned by compute_thickness_direction().

    For each radial station i:
      1. The local chord length c_i is measured as the cumulative arc
         length of that streamline (s_backbone).
      2. The absolute reference thickness (t_abs_ref), fixed once from the
         user-specified relative thickness at the HUB chord, is converted
         back into a LOCAL relative thickness t_rel_local = t_abs_ref / c_i
         - so the absolute (metric) thickness stays roughly constant
         across the span even though the relative thickness the profile
         generator actually uses varies with local chord. If t_ref_chord
         is given, it replaces the actual hub chord as the reference (used
         by the swept leading / trailing edges, so that lengthening or
         shortening the chords does not change the metal thickness).
      3. generate_hydro_profile() returns the normalized camber (yc) and
         half-thickness (yt) distributions for this station and profile
         family; camber_offset and thick_offset scale them back to
         physical units using c_i.
      4. The extrados and intrados points are placed at
         mean_surface +/- (camber_offset + thick_offset) along the local
         thickness direction (camber shifts both sides together, thickness
         pushes them apart). With streamsurface='cylinder' (Kaplan) or
         'sphere' (Deriaz) these offsets are applied as arc lengths on the
         streamline's surface of revolution (see offset_on_streamsurface),
         so thick blades stay flush with the hub and shroud.

    Returns the six (N_cuerda x N_radios) coordinate arrays for the
    extrados and intrados surfaces."""
    s_backbone = np.zeros((N_cuerda, N_radios))
    dx_m = np.diff(X_mid, axis=0)
    dy_m = np.diff(Y_mid, axis=0)
    dz_m = np.diff(Z_mid, axis=0)
    ds_m = np.sqrt(dx_m ** 2 + dy_m ** 2 + dz_m ** 2)
    s_backbone[1:, :] = np.cumsum(ds_m, axis=0)
    chord_lengths = s_backbone[-1, :]

    c_hub = chord_lengths[0] if t_ref_chord is None else t_ref_chord
    t_abs_ref = t_rel_input * c_hub

    Nx, Ny, Nz = compute_thickness_direction(X_mid, Y_mid, Z_mid)

    X_ext = np.zeros_like(X_mid); Y_ext = np.zeros_like(X_mid); Z_ext = np.zeros_like(X_mid)
    X_int = np.zeros_like(X_mid); Y_int = np.zeros_like(X_mid); Z_int = np.zeros_like(X_mid)

    for i in range(N_radios):
        c_i = chord_lengths[i]
        t_rel_local = t_abs_ref / c_i

        yc_base, yt_base = generate_hydro_profile(profile_type, N_cuerda, t_rel_local, i, N_radios,
                                                    hub_to_tip_ratio, m_hub, p_hub, m_tip, p_tip)

        camber_offset = yc_base * c_i
        thick_offset = yt_base * c_i

        offset_ext = camber_offset + thick_offset
        offset_int = camber_offset - thick_offset

        P_i = np.column_stack([X_mid[:, i], Y_mid[:, i], Z_mid[:, i]])
        N_i = np.column_stack([Nx[:, i], Ny[:, i], Nz[:, i]])

        P_ext = offset_on_streamsurface(P_i, N_i, offset_ext, streamsurface)
        P_int = offset_on_streamsurface(P_i, N_i, offset_int, streamsurface)
        X_ext[:, i], Y_ext[:, i], Z_ext[:, i] = P_ext[:, 0], P_ext[:, 1], P_ext[:, 2]
        X_int[:, i], Y_int[:, i], Z_int[:, i] = P_int[:, 0], P_int[:, 1], P_int[:, 2]

    return X_ext, Y_ext, Z_ext, X_int, Y_int, Z_int


def surf2patch_triangles(X, Y, Z):
    """Converts a structured (R x C) point grid into a triangulated mesh:
    every quad cell of the grid is split into two triangles, sharing the
    diagonal from the cell's (row, col) corner to its (row+1, col+1)
    corner. Returns (F, V): F is an (n_triangles x 3) integer array of
    vertex indices into V, and V is an (R*C x 3) array of the flattened
    vertex coordinates (row-major / 'C' order, matching how F's indices
    are computed: index = row * C + col)."""
    R, C = X.shape
    V = np.column_stack([X.ravel(order='C'), Y.ravel(order='C'), Z.ravel(order='C')])
    r_idx, c_idx = np.meshgrid(np.arange(R - 1), np.arange(C - 1), indexing='ij')
    i1 = (r_idx * C + c_idx).ravel()
    i2 = (r_idx * C + c_idx + 1).ravel()
    i3 = ((r_idx + 1) * C + c_idx + 1).ravel()
    i4 = ((r_idx + 1) * C + c_idx).ravel()
    F1 = np.column_stack([i1, i2, i3])
    F2 = np.column_stack([i1, i3, i4])
    F = np.vstack([F1, F2]).astype(np.int64)
    return F, V


def build_export_mesh(X_ext, Y_ext, Z_ext, X_int, Y_int, Z_int, X_mid, Y_mid, Z_mid, is_solid):
    """Assembles the final, exportable triangulated mesh for ONE blade.

    If is_solid is False, simply triangulates the mean surface alone (a
    single, zero-thickness sheet) and returns it - used for the
    "Mean Surface Only" export option.

    If is_solid is True, builds a WATERTIGHT closed solid from six
    triangulated patches:
      - the extrados (pressure side) surface,
      - the intrados (suction side) surface, with its triangle winding
        order flipped ([:, [0,2,1]]) so its normals point outward
        (opposite sense to the extrados, since it faces the other way),
      - four thin "cap" strips closing the remaining open edges: leading
        edge (row 0, winding flipped), trailing edge (row -1), hub end
        (column 0, winding flipped), and tip end (column -1) - each cap is
        itself triangulated by treating the two matching extrados/intrados
        edge curves as a 2-row structured grid via surf2patch_triangles().

    All six patches are concatenated with independently-offset vertex
    index blocks, then np.unique(..., return_inverse=True) welds any
    duplicate vertices shared between adjacent patches (e.g. the leading
    edge cap and the extrados patch legitimately share their first row of
    points) into single, shared mesh vertices - this is what makes the
    result a single watertight manifold instead of six disconnected
    pieces, which matters for any downstream CAD import or 3D printing.
    Degenerate (zero-area) triangles are then removed and the whole mesh is
    oriented so its normals point outward."""
    if not is_solid:
        return surf2patch_triangles(X_mid, Y_mid, Z_mid)

    F_ext, V_ext = surf2patch_triangles(X_ext, Y_ext, Z_ext)

    F_int, V_int = surf2patch_triangles(X_int, Y_int, Z_int)
    F_int = F_int[:, [0, 2, 1]]

    # Cap windings chosen so that every interior edge of the welded mesh is
    # traversed once in each direction (consistently oriented manifold).
    F_le, V_le = surf2patch_triangles(
        np.vstack([X_ext[0, :], X_int[0, :]]),
        np.vstack([Y_ext[0, :], Y_int[0, :]]),
        np.vstack([Z_ext[0, :], Z_int[0, :]]))
    F_le = F_le[:, [0, 2, 1]]

    F_te, V_te = surf2patch_triangles(
        np.vstack([X_ext[-1, :], X_int[-1, :]]),
        np.vstack([Y_ext[-1, :], Y_int[-1, :]]),
        np.vstack([Z_ext[-1, :], Z_int[-1, :]]))

    F_hub, V_hub = surf2patch_triangles(
        np.column_stack([X_ext[:, 0], X_int[:, 0]]),
        np.column_stack([Y_ext[:, 0], Y_int[:, 0]]),
        np.column_stack([Z_ext[:, 0], Z_int[:, 0]]))
    F_hub = F_hub[:, [0, 2, 1]]

    F_tip, V_tip = surf2patch_triangles(
        np.column_stack([X_ext[:, -1], X_int[:, -1]]),
        np.column_stack([Y_ext[:, -1], Y_int[:, -1]]),
        np.column_stack([Z_ext[:, -1], Z_int[:, -1]]))

    V_all = np.vstack([V_ext, V_int, V_le, V_te, V_hub, V_tip])

    off_ext = 0
    off_int = off_ext + len(V_ext)
    off_le = off_int + len(V_int)
    off_te = off_le + len(V_le)
    off_hub = off_te + len(V_te)
    off_tip = off_hub + len(V_hub)

    F_all = np.vstack([
        F_ext + off_ext, F_int + off_int, F_le + off_le,
        F_te + off_te, F_hub + off_hub, F_tip + off_tip,
    ])

    V_final, inverse = np.unique(V_all, axis=0, return_inverse=True)
    F_final = inverse.ravel()[F_all]

    # Drop the zero-area triangles left by caps that collapse where the
    # extrados and intrados meet (zero-thickness LE/TE).
    F_final = F_final[(F_final[:, 0] != F_final[:, 1]) & (F_final[:, 1] != F_final[:, 2])
                      & (F_final[:, 0] != F_final[:, 2])]

    # Make the normals point OUTWARD: the side that ends up outside depends on
    # the blade handedness (it differs between Kaplan and Deriaz), so check the
    # signed volume of the closed mesh and flip every triangle if negative.
    a, b, c = V_final[F_final[:, 0]], V_final[F_final[:, 1]], V_final[F_final[:, 2]]
    if np.einsum('ij,ij->i', a, np.cross(b, c)).sum() < 0:
        F_final = F_final[:, [0, 2, 1]]
    return F_final, V_final


def write_stl_ascii(filename, F, V):
    """Writes a mesh (F: triangle vertex-index array, V: vertex coordinate
    array) to an ASCII STL file. Each triangle's outward normal is
    computed directly from its own vertices via cross((p2-p1), (p3-p1)),
    normalized to unit length (degenerate zero-area triangles are written
    with a zero normal rather than raising a division error). ASCII STL
    (as opposed to the more compact binary STL variant) is used for
    maximum compatibility and human-readability, at the cost of a larger
    file size - acceptable given these are single-blade meshes, not
    full assemblies."""
    with open(filename, 'w') as f:
        f.write('solid HydroTurbineBlade\n')
        for tri in F:
            p1, p2, p3 = V[tri[0]], V[tri[1]], V[tri[2]]
            normal = np.cross(p2 - p1, p3 - p1)
            n_len = np.linalg.norm(normal)
            normal = normal / n_len if n_len > 0 else np.zeros(3)
            f.write(f'  facet normal {normal[0]:e} {normal[1]:e} {normal[2]:e}\n')
            f.write('    outer loop\n')
            f.write(f'      vertex {p1[0]:e} {p1[1]:e} {p1[2]:e}\n')
            f.write(f'      vertex {p2[0]:e} {p2[1]:e} {p2[2]:e}\n')
            f.write(f'      vertex {p3[0]:e} {p3[1]:e} {p3[2]:e}\n')
            f.write('    endloop\n')
            f.write('  endfacet\n')
        f.write('endsolid HydroTurbineBlade\n')


# =============================================================================
# PARAMETRIC CAD EXPORT (STEP / IGES) - exact B-spline (NURBS) surfaces
# =============================================================================
# STL stores the blade as flat triangles, so all curvature between vertices
# is lost. For STEP/IGES the computed point grids are instead converted into
# bicubic B-spline surfaces that INTERPOLATE every computed point exactly
# (global surface interpolation, Piegl & Tiller, "The NURBS Book", A9.4), so
# the CAD file carries the same smooth, parametric geometry the solver
# produced. Coordinates are written in millimetres (the native length unit
# of CAD packages); the solver itself works in metres.
#
# Patch layout of the solid blade (u = chordwise LE->TE, v = spanwise
# hub->tip):
#   - Extrados / Intrados: bicubic surfaces through the two side grids.
#   - Hub / Tip caps: ruled surfaces between the extrados and intrados
#     boundary curves (same idea as the STL end caps, but exact).
#   - LE / TE faces: ruled surfaces, only created where the two sides do not
#     already meet (e.g. the finite NACA trailing-edge thickness).
# Because every cap is built from the very same boundary control points as
# the side surfaces, adjacent patches share their edges EXACTLY, which is
# what allows a CAD kernel to sew them into a watertight solid.

CAD_SCALE_MM = 1000.0   # solver metres -> CAD millimetres
CAD_TOL_MM = 1e-3       # 1 micron: coincidence / sewing tolerance


def occ_kernel_available():
    """True if the OpenCASCADE Python bindings (OCP, `pip install cadquery-ocp`)
    are importable. Only needed to export STEP as a closed B-Rep SOLID; the
    IGES writer and the STEP surface fallback below are pure Python."""
    import importlib.util
    try:
        return importlib.util.find_spec('OCP') is not None
    except (ImportError, ValueError):
        return False


def _bspline_basis_matrix(params, knots, degree):
    """Collocation matrix N[k, i] = N_{i,degree}(params[k]) of a clamped
    B-spline basis (Cox-de Boor recursion, The NURBS Book A2.1 / A2.2)."""
    n_ctrl = len(knots) - degree - 1
    N = np.zeros((len(params), n_ctrl))
    left = np.zeros(degree + 1)
    right = np.zeros(degree + 1)
    for k, t in enumerate(params):
        if t >= knots[n_ctrl]:
            span = n_ctrl - 1
        else:
            span = int(np.searchsorted(knots, t, side='right') - 1)
        Nb = np.zeros(degree + 1)
        Nb[0] = 1.0
        for j in range(1, degree + 1):
            left[j] = t - knots[span + 1 - j]
            right[j] = knots[span + j] - t
            saved = 0.0
            for r in range(j):
                temp = Nb[r] / (right[r + 1] + left[j - r])
                Nb[r] = saved + right[r + 1] * temp
                saved = left[j - r] * temp
            Nb[j] = saved
        N[k, span - degree:span + 1] = Nb
    return N


def _chord_params(grids, axis):
    """Averaged chord-length parameters in [0, 1] along `axis` (0 = chordwise,
    1 = spanwise) of one or more (Nu x Nv x 3) point grids. Sharing the SAME
    parameters between the extrados and intrados guarantees that their common
    boundary curves (e.g. the leading edge) come out identical."""
    total, n_valid = None, 0
    for G in grids:
        Gm = G if axis == 0 else G.transpose(1, 0, 2)
        seg = np.linalg.norm(np.diff(Gm, axis=0), axis=-1)
        length = seg.sum(axis=0)
        ok = length > 0
        if not np.any(ok):
            continue
        cum = np.vstack([np.zeros((1, seg.shape[1])), np.cumsum(seg, axis=0)])
        p = (cum[:, ok] / length[ok]).sum(axis=1)
        total = p if total is None else total + p
        n_valid += int(ok.sum())
    n = grids[0].shape[axis]
    if total is None:
        return np.linspace(0.0, 1.0, n)
    params = total / n_valid
    params[0], params[-1] = 0.0, 1.0
    return params


def _averaged_knots(params, degree):
    """Clamped knot vector by parameter averaging (The NURBS Book, eq. 9.8),
    which keeps the interpolation matrix well-conditioned."""
    n = len(params) - 1
    inner = [np.mean(params[j:j + degree]) for j in range(1, n - degree + 1)]
    return np.concatenate([np.zeros(degree + 1), inner, np.ones(degree + 1)])


def interpolate_bspline_surface(P, u_params, v_params, degree=3):
    """Global interpolation of an (Nu x Nv x 3) point grid by a B-spline
    surface passing exactly through every point. Returns a dict with the
    (Nu x Nv x 3) control net, both knot vectors and both degrees."""
    Nu, Nv, _ = P.shape
    du, dv = min(degree, Nu - 1), min(degree, Nv - 1)
    U = _averaged_knots(u_params, du)
    V = _averaged_knots(v_params, dv)
    Au = _bspline_basis_matrix(u_params, U, du)
    Av = _bspline_basis_matrix(v_params, V, dv)
    R = np.linalg.solve(Au, P.reshape(Nu, -1)).reshape(Nu, Nv, 3)
    C = np.linalg.solve(Av, R.transpose(1, 0, 2).reshape(Nv, -1))
    C = C.reshape(Nv, Nu, 3).transpose(1, 0, 2)
    return {'poles': C, 'knots_u': U, 'knots_v': V, 'degree_u': du, 'degree_v': dv}


def _ruled_patch(curve0, curve1, knots, degree, along_u):
    """Ruled (degree-1) B-spline surface between two B-spline curves sharing
    the same knot vector. along_u=True means the curves run along u."""
    linear = np.array([0.0, 0.0, 1.0, 1.0])
    if along_u:
        return {'poles': np.stack([curve0, curve1], axis=1), 'knots_u': knots,
                'knots_v': linear, 'degree_u': degree, 'degree_v': 1}
    return {'poles': np.stack([curve0, curve1], axis=0), 'knots_u': linear,
            'knots_v': knots, 'degree_u': 1, 'degree_v': degree}


def build_cad_patches(X_ext, Y_ext, Z_ext, X_int, Y_int, Z_int, X_mid, Y_mid, Z_mid, is_solid):
    """Converts the computed blade grids into a list of (name, B-spline
    surface) patches in millimetres, ready for the STEP / IGES writers.
    is_solid=False exports the mean surface only (single open patch)."""
    s = CAD_SCALE_MM
    if not is_solid:
        M = np.stack([X_mid, Y_mid, Z_mid], axis=-1) * s
        surf = interpolate_bspline_surface(M, _chord_params([M], 0), _chord_params([M], 1))
        return [('MeanSurface', surf)]

    E = np.stack([X_ext, Y_ext, Z_ext], axis=-1) * s
    I = np.stack([X_int, Y_int, Z_int], axis=-1) * s

    # Where the two sides meet (zero-thickness LE/TE, within tolerance) make
    # them coincide exactly, so no sliver face below tolerance is created.
    edge_open = {}
    for row in (0, -1):
        gap = float(np.max(np.linalg.norm(E[row] - I[row], axis=-1)))
        if gap <= 10 * CAD_TOL_MM:
            avg = 0.5 * (E[row] + I[row])
            E[row], I[row] = avg, avg
            edge_open[row] = False
        else:
            edge_open[row] = True

    u_par = _chord_params([E, I], 0)
    v_par = _chord_params([E, I], 1)
    ext = interpolate_bspline_surface(E, u_par, v_par)
    intr = interpolate_bspline_surface(I, u_par, v_par)
    for row in (0, -1):
        if not edge_open[row]:
            intr['poles'][row] = ext['poles'][row]   # bit-identical shared edge

    Pe, Pi = ext['poles'], intr['poles']
    U, V, du, dv = ext['knots_u'], ext['knots_v'], ext['degree_u'], ext['degree_v']
    patches = [
        ('Extrados', ext),
        ('Intrados', intr),
        ('HubCap', _ruled_patch(Pe[:, 0], Pi[:, 0], U, du, along_u=True)),
        ('TipCap', _ruled_patch(Pe[:, -1], Pi[:, -1], U, du, along_u=True)),
    ]
    if edge_open[0]:
        patches.append(('LeadingEdge', _ruled_patch(Pe[0], Pi[0], V, dv, along_u=False)))
    if edge_open[-1]:
        patches.append(('TrailingEdge', _ruled_patch(Pe[-1], Pi[-1], V, dv, along_u=False)))
    return patches


def _knots_to_mults(knots, tol=1e-12):
    """Clamped knot vector -> (distinct knot values, multiplicities)."""
    values, mults = [float(knots[0])], [1]
    for k in knots[1:]:
        if abs(k - values[-1]) <= tol:
            mults[-1] += 1
        else:
            values.append(float(k))
            mults.append(1)
    return values, mults


def _fmt_real(v, digits=12):
    """Real number formatted for STEP/IGES (always with a decimal point)."""
    s = f"{float(v):.{digits}G}"
    if 'E' in s:
        mant, exp = s.split('E')
        if '.' not in mant:
            mant += '.'
        return f"{mant}E{exp}"
    return s if '.' in s else s + '.'


def write_iges_nurbs(filename, patches):
    """Writes the patches as exact IGES 5.3 rational B-spline surfaces
    (entity 128) in millimetres, with the standard fixed 80-column
    Start / Global / Directory / Parameter / Terminate sections. Every CAD
    package imports these as smooth NURBS surfaces (most can knit them into
    a solid on import); no external library is required."""
    import os
    now = datetime.datetime.now().strftime('%Y%m%d.%H%M%S')

    def hstr(text):
        return f"{len(text)}H{text}"

    def wrap(tokens, width, end=';'):
        lines, cur = [], ''
        for i, tok in enumerate(tokens):
            piece = tok + (end if i == len(tokens) - 1 else ',')
            while len(piece) > width:          # only long Hollerith strings
                if cur:
                    lines.append(cur); cur = ''
                lines.append(piece[:width]); piece = piece[width:]
            if len(cur) + len(piece) > width:
                lines.append(cur); cur = ''
            cur += piece
        if cur:
            lines.append(cur)
        return lines

    max_coord = max(float(np.max(np.abs(surf['poles']))) for _, surf in patches)
    global_params = [
        hstr(','), hstr(';'), hstr('HydroTurbineBlade'), hstr(os.path.basename(filename)),
        hstr('KaplanDeriaz3D'), hstr('KaplanDeriaz3D Python'),
        '32', '38', '6', '308', '15', hstr('HydroTurbineBlade'),
        '1.0', '2', hstr('MM'), '1', '1.0', hstr(now),
        _fmt_real(CAD_TOL_MM), _fmt_real(max_coord), '', '', '11', '0', hstr(now),
    ]

    start_lines = ['KaplanDeriaz3D - hydraulic turbine blade, exact B-spline surfaces (mm)']
    global_lines = wrap(global_params, 72)
    dir_lines, param_lines = [], []

    for idx, (name, surf) in enumerate(patches):
        P = surf['poles']
        nu, nv = P.shape[0], P.shape[1]
        tokens = ['128', str(nu - 1), str(nv - 1), str(surf['degree_u']), str(surf['degree_v']),
                  '0', '0', '1', '0', '0']
        tokens += [_fmt_real(k) for k in surf['knots_u']]
        tokens += [_fmt_real(k) for k in surf['knots_v']]
        tokens += ['1.'] * (nu * nv)
        for j in range(nv):                    # first (u) index varies fastest
            for i in range(nu):
                tokens += [_fmt_real(c) for c in P[i, j]]
        tokens += ['0.', '1.', '0.', '1.']

        de_seq = 2 * idx + 1
        p_start = len(param_lines) + 1
        for line in wrap(tokens, 64):
            param_lines.append(f"{line:<64}{de_seq:>8}")
        n_lines = len(param_lines) - p_start + 1
        label = name.upper()[:8]
        dir_lines.append(f"{128:>8}{p_start:>8}{0:>8}{0:>8}{0:>8}{0:>8}{0:>8}{0:>8}{'00000000':>8}")
        dir_lines.append(f"{128:>8}{0:>8}{0:>8}{n_lines:>8}{0:>8}{'':>8}{'':>8}{label:>8}{0:>8}")

    with open(filename, 'w', encoding='ascii', newline='\n') as f:
        for sec, lines in (('S', start_lines), ('G', global_lines), ('D', dir_lines), ('P', param_lines)):
            for n, line in enumerate(lines, start=1):
                f.write(f"{line:<72}{sec}{n:>7}\n")
        term = (f"S{len(start_lines):>7}G{len(global_lines):>7}"
                f"D{len(dir_lines):>7}P{len(param_lines):>7}")
        f.write(f"{term:<72}T{1:>7}\n")


def write_step_nurbs_surfaces(filename, patches):
    """Pure-Python STEP AP214 writer (fallback when OpenCASCADE is not
    installed): exports the patches as exact B-spline surfaces in a
    geometric set (millimetres). The geometry is identical to the solid
    export, but the faces are not sewn together - CAD packages import them
    as surfaces that can be knitted into a solid."""
    import os
    lines = []

    def add(text):
        lines.append(text)
        return f"#{len(lines)}"

    ctx_app = add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')")
    add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{ctx_app})")
    ctx_prod = add(f"PRODUCT_CONTEXT('',{ctx_app},'mechanical')")
    prod = add(f"PRODUCT('HydroTurbineBlade','HydroTurbineBlade','',({ctx_prod}))")
    add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({prod}))")
    form = add(f"PRODUCT_DEFINITION_FORMATION('','',{prod})")
    ctx_def = add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{ctx_app},'design')")
    pdef = add(f"PRODUCT_DEFINITION('design','',{form},{ctx_def})")
    pds = add(f"PRODUCT_DEFINITION_SHAPE('','',{pdef})")

    u_len = add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )")
    u_ang = add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )")
    u_sol = add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )")
    unc = add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({_fmt_real(CAD_TOL_MM)}),{u_len},"
              f"'distance_accuracy_value','confusion accuracy')")
    geo_ctx = add(f"( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({unc})) "
                  f"GLOBAL_UNIT_ASSIGNED_CONTEXT(({u_len},{u_ang},{u_sol})) REPRESENTATION_CONTEXT('',''))")

    surf_refs = []
    for name, surf in patches:
        P = surf['poles']
        rows = []
        for i in range(P.shape[0]):
            refs = [add("CARTESIAN_POINT('',(" + ",".join(_fmt_real(c) for c in P[i, j]) + "))")
                    for j in range(P.shape[1])]
            rows.append("(" + ",".join(refs) + ")")
        ku, mu = _knots_to_mults(surf['knots_u'])
        kv, mv = _knots_to_mults(surf['knots_v'])
        surf_refs.append(add(
            f"B_SPLINE_SURFACE_WITH_KNOTS('{name}',{surf['degree_u']},{surf['degree_v']},"
            f"({','.join(rows)}),.UNSPECIFIED.,.F.,.F.,.F.,"
            f"({','.join(map(str, mu))}),({','.join(map(str, mv))}),"
            f"({','.join(_fmt_real(k) for k in ku)}),({','.join(_fmt_real(k) for k in kv)}),"
            f".UNSPECIFIED.)"))

    gset = add(f"GEOMETRIC_SET('HydroTurbineBlade',({','.join(surf_refs)}))")
    rep = add(f"GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION('HydroTurbineBlade',({gset}),{geo_ctx})")
    add(f"SHAPE_DEFINITION_REPRESENTATION({pds},{rep})")

    stamp = datetime.datetime.now().strftime('%Y-%m-%dT%H:%M:%S')
    with open(filename, 'w', encoding='ascii', newline='\n') as f:
        f.write("ISO-10303-21;\nHEADER;\n")
        f.write("FILE_DESCRIPTION(('KaplanDeriaz3D hydraulic turbine blade - B-spline surfaces'),'2;1');\n")
        f.write(f"FILE_NAME('{os.path.basename(filename)}','{stamp}',(''),(''),"
                f"'KaplanDeriaz3D','KaplanDeriaz3D Python','');\n")
        f.write("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n")
        for n, text in enumerate(lines, start=1):
            f.write(f"#{n}={text};\n")
        f.write("ENDSEC;\nEND-ISO-10303-21;\n")


def build_occ_shape(patches, is_solid):
    """Builds an OpenCASCADE shape from the patches: a single face for the
    mean surface, or - for the solid blade - the faces sewn into a closed
    shell and turned into a validated B-Rep SOLID. Returns (shape, kind)
    with kind in {'solid', 'shell', 'face'}; 'shell' is only returned if the
    solid could not be validated (the sewn surfaces are still exported)."""
    from OCP.gp import gp_Pnt
    try:    # OCP 7.x (OpenCASCADE 7)
        from OCP.TColgp import TColgp_Array2OfPnt
        from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
    except ImportError:   # OCP 8.x renamed the NCollection array bindings
        from OCP.collections import (Array2_gp_Pnt as TColgp_Array2OfPnt,
                                     Array1_double as TColStd_Array1OfReal,
                                     Array1_int as TColStd_Array1OfInteger)
    from OCP.Geom import Geom_BSplineSurface
    from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeFace, BRepBuilderAPI_Sewing,
                                    BRepBuilderAPI_MakeSolid)
    from OCP.TopAbs import TopAbs_SHELL
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from OCP.ShapeFix import ShapeFix_Solid
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.GProp import GProp_GProps
    from OCP.BRepGProp import BRepGProp

    def real_array(values):
        arr = TColStd_Array1OfReal(1, len(values))
        for i, v in enumerate(values, start=1):
            arr.SetValue(i, float(v))
        return arr

    def int_array(values):
        arr = TColStd_Array1OfInteger(1, len(values))
        for i, v in enumerate(values, start=1):
            arr.SetValue(i, int(v))
        return arr

    faces = []
    for _, surf in patches:
        P = surf['poles']
        nu, nv = P.shape[0], P.shape[1]
        poles = TColgp_Array2OfPnt(1, nu, 1, nv)
        for i in range(nu):
            for j in range(nv):
                poles.SetValue(i + 1, j + 1, gp_Pnt(*map(float, P[i, j])))
        ku, mu = _knots_to_mults(surf['knots_u'])
        kv, mv = _knots_to_mults(surf['knots_v'])
        geom = Geom_BSplineSurface(poles, real_array(ku), real_array(kv), int_array(mu),
                                   int_array(mv), surf['degree_u'], surf['degree_v'], False, False)
        faces.append(BRepBuilderAPI_MakeFace(geom, CAD_TOL_MM).Face())

    if not is_solid or len(faces) == 1:
        return faces[0], 'face'

    sewing = BRepBuilderAPI_Sewing(CAD_TOL_MM)
    for face in faces:
        sewing.Add(face)
    sewing.Perform()
    sewed = sewing.SewedShape()

    to_shell = getattr(TopoDS, 'Shell_s', None) or TopoDS.Shell   # OCP 7 / OCP 8 naming
    shells = []
    exp = TopExp_Explorer(sewed, TopAbs_SHELL)
    while exp.More():
        shells.append(to_shell(exp.Current()))
        exp.Next()
    if len(shells) != 1:
        return sewed, 'shell'

    maker = BRepBuilderAPI_MakeSolid(shells[0])
    if not maker.IsDone():
        return shells[0], 'shell'
    fixer = ShapeFix_Solid(maker.Solid())   # also orients the faces outward
    fixer.Perform()
    solid = fixer.Solid()

    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, props)
    if not BRepCheck_Analyzer(solid).IsValid() or props.Mass() <= 0:
        return shells[0], 'shell'
    return solid, 'solid'


def write_step_occ(filename, shape):
    """Writes an OpenCASCADE shape to STEP AP214 in millimetres."""
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
    from OCP.Interface import Interface_Static
    from OCP.IFSelect import IFSelect_RetDone

    writer = STEPControl_Writer()   # also initialises the STEP parameters below
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    Interface_Static.SetCVal_s("write.step.unit", "MM")
    Interface_Static.SetCVal_s("write.step.product.name", "HydroTurbineBlade")
    if writer.Transfer(shape, STEPControl_AsIs) != IFSelect_RetDone:
        raise RuntimeError("OpenCASCADE could not translate the geometry to STEP.")
    if writer.Write(filename) != IFSelect_RetDone:
        raise RuntimeError(f"OpenCASCADE could not write the STEP file: {filename}")


def export_step(filename, patches, is_solid):
    """STEP export entry point. With OpenCASCADE available, writes a closed
    B-Rep solid (or a single face for the mean surface); otherwise falls back
    to the pure-Python B-spline surface writer. Returns a short description
    of what was written, for the user-facing confirmation message."""
    if occ_kernel_available():
        shape, kind = build_occ_shape(patches, is_solid)
        write_step_occ(filename, shape)
        return {
            'solid': "Closed B-Rep solid (exact B-spline faces, OpenCASCADE kernel).",
            'shell': ("Sewn B-spline surfaces (OpenCASCADE could not validate a closed solid;\n"
                      "use your CAD 'knit / sew surfaces' tool to close it)."),
            'face': "Single exact B-spline surface (mean surface).",
        }[kind]
    write_step_nurbs_surfaces(filename, patches)
    return ("Exact B-spline surfaces (not sewn). Install 'cadquery-ocp' (pip) to export\n"
            "the blade as a closed B-Rep solid.")


# =============================================================================
# AUXILIARY WIDGET BUILDERS
# =============================================================================

def make_double_spin(value, minimum, maximum, decimals=2, step=0.1):
    """Creates a QDoubleSpinBox. Deliberately has NO tooltip of its own:
    tooltips live only on the field's label (see add_row), never on the
    input widget itself."""
    sp = QDoubleSpinBox()
    sp.setDecimals(decimals)
    sp.setRange(minimum, maximum)
    sp.setSingleStep(step)
    sp.setValue(value)
    return sp


def make_int_spin(value, minimum, maximum):
    """Creates a QSpinBox. See make_double_spin() docstring re: tooltips."""
    sp = QSpinBox()
    sp.setRange(minimum, maximum)
    sp.setValue(value)
    return sp


def add_row(grid, row, label_text, widget, tooltip=None, bold=False):
    """Adds a label + widget pair to a QGridLayout. The tooltip (if any) is
    applied ONLY to the label, so hovering the parameter name shows the
    explanation while the input field itself stays tooltip-free."""
    lbl = QLabel(label_text)
    if bold:
        f = lbl.font(); f.setBold(True); lbl.setFont(f)
    if tooltip:
        lbl.setToolTip(tooltip)
    grid.addWidget(lbl, row, 0)
    grid.addWidget(widget, row, 1)
    return lbl


# =============================================================================
# MAIN WINDOW
# =============================================================================

# =============================================================================
# STYLESHEETS (QSS) - light mode / dark mode
# =============================================================================
APP_STYLESHEET_LIGHT = """
QMainWindow, QWidget {
    background-color: #F1F3F7;
    color: #1E2430;
    font-family: "Segoe UI", "Cantarell", sans-serif;
    font-size: 10pt;
}

QWidget#HeaderBanner {
    background-color: #F0F4F8; /* Light background (soft blue/gray) */
    border-bottom: 1px solid #D1D9E6; /* Optional subtle border to mark the boundary */
}

QLabel#HeaderTitle {
    color: #1A2536; /* Dark blue/gray for primary text */
    font-size: 15pt;
    font-weight: 600;
}

QLabel#HeaderSubtitle {
    color: #5A6B82; /* Medium gray for the subtitle */
    font-size: 9pt;
}

QTabWidget::pane {
    border: 1px solid #D4D9E2;
    border-radius: 0px;
    background-color: #FFFFFF;
    top: -1px;
}
QTabBar::tab {
    background: #E4E8F0;
    color: #384154;
    padding: 7px 16px;
    border-top-left-radius: 0px;
    border-top-right-radius: 0px;
    margin-right: 2px;
    font-weight: 600;
}
QTabBar::tab:selected {
    background: #FFFFFF;
    color: #14406E;
    border: 1px solid #D4D9E2;
    border-bottom: none;
}
QTabBar::tab:hover { background: #EFF3FA; }

QGroupBox {
    background-color: #FFFFFF;
    border: 1px solid #DDE2EA;
    border-radius: 0px;
    margin-top: 10px;
    padding: 7px 6px 6px 6px;
    font-weight: 600;
    color: #23324A;
}
QGroupBox::title {
    subcontrol-origin: margin;
    subcontrol-position: top left;
    left: 10px;
    padding: 0 6px;
    color: #14406E;
    background-color: #FFFFFF;
}

QLabel { color: #2B3242; }

QComboBox, QDoubleSpinBox, QSpinBox {
    background-color: #FFFFFF;
    border: 1px solid #C7CEDA;
    border-radius: 0px;
    padding: 3px 6px;
    min-height: 20px;
    selection-background-color: #1F87E6;
}
QComboBox:hover, QDoubleSpinBox:hover, QSpinBox:hover { border: 1px solid #1F87E6; }
QComboBox:focus, QDoubleSpinBox:focus, QSpinBox:focus { border: 1px solid #14406E; }
QComboBox::drop-down { border: none; width: 18px; }

QPushButton {
    border-radius: 0px;
    padding: 7px 10px;
    font-weight: 600;
    border: none;
}
QPushButton:disabled { background-color: #C6CCD6 !important; color: #8A8F99 !important; }
QPushButton#ComputeBtn { background-color: #1F87E6; color: white; font-size: 10.5pt; }
QPushButton#ComputeBtn:hover { background-color: #1B76C9; }
QPushButton#ComputeBtn:pressed { background-color: #155C9E; }
QPushButton#ExportCadBtn { background-color: #2E9E4C; color: white; }
QPushButton#ExportCadBtn:hover { background-color: #268A41; }
QPushButton#ExportExcelBtn { background-color: #D97318; color: white; }
QPushButton#ExportExcelBtn:hover { background-color: #C1650F; }
QPushButton#SecondaryBtn { background-color: #E4E8F0; color: #23324A; }
QPushButton#SecondaryBtn:hover { background-color: #D6DCE7; }

QGroupBox#ExportGroup { background-color: #F3FAF4; border-color: #CDE9D2; }
QGroupBox#HydrofoilGroup { background-color: #F7F8FF; border-color: #DADEF5; }
QLabel#ExportInfoLabel { color: #2F6B3E; background-color: transparent; font-size: 9pt; font-weight: normal; }

QTableWidget {
    background-color: #FFFFFF;
    alternate-background-color: #F6F8FB;
    gridline-color: #E7EAF0;
    border: 1px solid #DDE2EA;
    border-radius: 0px;
    selection-background-color: #DCEBFB;
    selection-color: #14406E;
}
QTableWidget::item { padding: 0px 10px; border-bottom: 1px solid #EDF0F5; }
QTableWidget::item:hover { background-color: #E6F0FC; }
QHeaderView::section {
    background-color: #EEF1F6;
    color: #23324A;
    padding: 5px;
    border: none;
    border-bottom: 1px solid #DDE2EA;
    font-weight: 600;
}

QMenuBar { background-color: #16233D; color: #E7ECF5; padding: 2px; }
QMenuBar::item { background: transparent; padding: 5px 10px; border-radius: 0px; }
QMenuBar::item:selected { background: #24365C; }
QMenu { background-color: #FFFFFF; border: 1px solid #D4D9E2; }
QMenu::item { padding: 6px 22px 6px 14px; }
QMenu::item:selected { background-color: #1F87E6; color: white; }
QMenu::separator { height: 1px; background: #E4E8F0; margin: 4px 6px; }

QStatusBar { background-color: #EEF1F6; border-top: 1px solid #DDE2EA; }
QStatusBar QLabel { color: #4A5468; }

QScrollBar:vertical { background: #F1F3F7; width: 11px; margin: 0; }
QScrollBar::handle:vertical { background: #C7CEDA; border-radius: 0px; min-height: 24px; }
QScrollBar::handle:vertical:hover { background: #ABB4C4; }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; }

QSplitter::handle { background-color: #E4E8F0; }

QToolTip {
    background-color: #FFFFE9;
    color: #1E2430;
    border: 1px solid #C9C9A8;
    padding: 4px 7px;
}
"""

APP_STYLESHEET_DARK = """
QMainWindow, QWidget {
    background-color: #1B1F2A;
    color: #F0F4F8;
    font-family: "Segoe UI", "Cantarell", sans-serif;
    font-size: 10pt;
}

QLabel#HeaderTitle {
    color: #FFFFFF;
    font-size: 15pt;
    font-weight: 600;
}
QLabel#HeaderSubtitle {
    color: #C2D6EE;
    font-size: 9pt;
}
QWidget#HeaderBanner {
    background-color: #0C1220;
}

QTabWidget::pane {
    border: 1px solid #333B4D;
    border-radius: 0px;
    background-color: #232837;
    top: -1px;
}
QTabBar::tab {
    background: #262C3B;
    color: #E6F0FA;
    padding: 7px 16px;
    border-top-left-radius: 0px;
    border-top-right-radius: 0px;
    margin-right: 2px;
    font-weight: 600;
}
QTabBar::tab:selected {
    background: #232837;
    color: #8BBFEE;
    border: 1px solid #333B4D;
    border-bottom: none;
}
QTabBar::tab:hover { background: #2D3446; }

QGroupBox {
    background-color: #232837;
    border: 1px solid #333B4D;
    border-radius: 0px;
    margin-top: 10px;
    padding: 7px 6px 6px 6px;
    font-weight: 500; /* Reduced from 600 to 500 for a softer weight */
    color: #F0F4F8;
}
QGroupBox::title {
    subcontrol-origin: margin;
    subcontrol-position: top left;
    left: 10px;
    padding: 0 6px;
    color: #8BBFEE; /* Muted blue, less harsh */
    font-weight: 500; /* Softer bold weight */
    background-color: #232837;
}

QLabel { color: #F0F4F8; }

QComboBox, QDoubleSpinBox, QSpinBox {
    background-color: #1B1F2A;
    color: #F0F4F8;
    border: 1px solid #3B4457;
    border-radius: 0px;
    padding: 3px 6px;
    min-height: 20px;
    selection-background-color: #1F87E6;
}
QComboBox:hover, QDoubleSpinBox:hover, QSpinBox:hover { border: 1px solid #1F87E6; }
QComboBox:focus, QDoubleSpinBox:focus, QSpinBox:focus { border: 1px solid #8BBFEE; }
QComboBox::drop-down { border: none; width: 18px; }
QComboBox QAbstractItemView {
    background-color: #232837; color: #F0F4F8; selection-background-color: #1F87E6;
}

QPushButton {
    border-radius: 0px;
    padding: 7px 10px;
    font-weight: 600;
    border: none;
}
QPushButton:disabled { background-color: #3A4152 !important; color: #8C9BB0 !important; }
QPushButton#ComputeBtn { background-color: #1F87E6; color: #FFFFFF; font-size: 10.5pt; }
QPushButton#ComputeBtn:hover { background-color: #2E96F5; }
QPushButton#ComputeBtn:pressed { background-color: #155C9E; }
QPushButton#ExportCadBtn { background-color: #2E9E4C; color: #FFFFFF; }
QPushButton#ExportCadBtn:hover { background-color: #37B058; }
QPushButton#ExportExcelBtn { background-color: #D97318; color: #FFFFFF; }
QPushButton#ExportExcelBtn:hover { background-color: #EA8226; }
QPushButton#SecondaryBtn { background-color: #2D3446; color: #F0F4F8; }
QPushButton#SecondaryBtn:hover { background-color: #3A4359; }

QGroupBox#ExportGroup { background-color: #1A2333; border-color: #2B3D5B; }
QGroupBox#HydrofoilGroup { background-color: #1D2130; border-color: #333B58; }
QLabel#ExportInfoLabel { color: #8FD3A2; background-color: transparent; font-size: 9pt; font-weight: normal; }

QTableWidget {
    background-color: #232837;
    alternate-background-color: #262C3D;
    color: #F0F4F8;
    gridline-color: #333B4D;
    border: 1px solid #333B4D;
    border-radius: 0px;
    selection-background-color: #234873;
    selection-color: #FFFFFF;
}
QTableWidget::item { padding: 0px 10px; border-bottom: 1px solid #2B3243; }
QTableWidget::item:hover { background-color: #2C3854; }
QHeaderView::section {
    background-color: #262C3B;
    color: #F0F4F8;
    padding: 5px;
    border: none;
    border-bottom: 1px solid #333B4D;
    font-weight: 600;
}

QMenuBar { background-color: #0C1220; color: #F0F4F8; padding: 2px; }
QMenuBar::item { background: transparent; padding: 5px 10px; border-radius: 0px; }
QMenuBar::item:selected { background: #232E47; }
QMenu { background-color: #232837; color: #F0F4F8; border: 1px solid #333B4D; }
QMenu::item { padding: 6px 22px 6px 14px; }
QMenu::item:selected { background-color: #1F87E6; color: #FFFFFF; }
QMenu::separator { height: 1px; background: #333B4D; margin: 4px 6px; }

QStatusBar { background-color: #1B1F2A; border-top: 1px solid #333B4D; }
QStatusBar QLabel { color: #DCE8F5; }

QScrollBar:vertical { background: #1B1F2A; width: 11px; margin: 0; }
QScrollBar::handle:vertical { background: #3B4457; border-radius: 0px; min-height: 24px; }
QScrollBar::handle:vertical:hover { background: #4C5773; }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; }

QSplitter::handle { background-color: #333B4D; }

QToolTip {
    background-color: #2A3040;
    color: #F0F4F8;
    border: 1px solid #4A5468;
    padding: 4px 7px;
}
"""


# =============================================================================
# RESULTS TABLE: explanation shown when hovering each parameter
# =============================================================================
RESULT_TOOLTIPS = {
    'Airfoil Selection': (
        "Hydrofoil family used to thicken the mean surface into the solid blade\n"
        "(Hydrofoil / mesh tab). It changes the blade thickness and camber, not the\n"
        "velocity triangles."),
    'Total Efficiency (eta_t)': (
        "Overall turbine efficiency:\n"
        "η_t = η_h · η_v · η_m\n"
        "(hydraulic × volumetric × mechanical)."),
    'Specific Speed (nq)': (
        "Kinematic specific speed (n_q):\n"
        "n_q = n · √Q / (g·H)^(3/4)\n\n"
        "A non-dimensional variable that correlates the operating conditions of the\n"
        "hydroelectric installation, where n is the rotational speed in rpm, Q the design\n"
        "flow rate in m³/s, g the gravitational acceleration and H the net head in m.\n"
        "It classifies the runner type: low n_q → radial (Francis-like) runners,\n"
        "high n_q → diagonal (Deriaz) and axial (Kaplan) runners."),
    'Integrated 3D Chord (L_chord_ref)': (
        "Reference chord: arc length of the 3D mean surface (leading edge → trailing\n"
        "edge) along the streamline at the mean radius. Together with the solidity σ\n"
        "it fixes the number of blades: Z = 2π·r_mean / (L_chord / σ)."),
    'Number of Blades (Z)': (
        "Blade count derived from the target solidity σ = chord / pitch at the mean\n"
        "radius, with pitch = 2π·r_mean / Z (clamped to 3-12 blades for Kaplan and\n"
        "4-12 for Deriaz)."),
    'Mean Hydraulic Radius (R_m)': (
        "Kaplan mean radius that splits the annulus into two equal areas:\n"
        "R_m = √((R_tip² + R_hub²) / 2).\n"
        "The reference chord and the blade count are evaluated here."),
    'Mean Spherical Radius (Re_mean)': (
        "Deriaz log-mean spherical radius:\n"
        "Re_mean = (Re_ext - Re_int) / ln(Re_ext / Re_int).\n"
        "The reference chord and the blade count are evaluated on this sphere."),
    'Gross Hydraulic Power (P_hyd)': (
        "Hydraulic power available to the turbine:\n"
        "P_hyd = ρ · g · Q0 · Hn."),
    'Net Mechanical Power (P_mech)': (
        "Power delivered at the shaft:\n"
        "P_mech = η_t · P_hyd."),
    'Shaft Torque (T)': (
        "Torque transmitted by the shaft:\n"
        "T = P_mech / ω."),
    'Angular Speed (omega)': (
        "Angular speed of the runner:\n"
        "ω = 2π · n / 60 (n in rpm)."),
    'Leading Edge z (hub / tip)': (
        "Axial position of the leading edge on the hub and tip cylinders.\n"
        "0 and 0 unless the swept leading edge (Kaplan) is enabled."),
    'Trailing Edge z (hub / tip)': (
        "Axial position of the trailing edge on the hub and tip cylinders.\n"
        "-L_z and -L_z unless the swept trailing edge (Kaplan) is enabled."),
    'Inlet Angle gamma1 (hub / tip)': (
        "Inlet cone angle of the leading edge on the hub (Re_int) and shroud (Re_ext)\n"
        "spheres. Equal unless the swept leading edge (Deriaz) is enabled."),
    'Outlet Angle gamma2 (hub / tip)': (
        "Outlet cone angle of the trailing edge on the hub (Re_int) and shroud (Re_ext)\n"
        "spheres. Equal unless the swept trailing edge (Deriaz) is enabled."),
    'Blade Chord (hub / tip)': (
        "3D arc length of the mean surface from leading to trailing edge on the hub\n"
        "and tip streamlines. Long tip chords mean more wetted surface (friction) and\n"
        "more overlap between neighbouring blades."),
    'Inlet Rel. Velocity W1 (hub / tip)': (
        "Relative velocity seen by the blade at the leading edge:\n"
        "W1 = √(Vm1² + (U1 - V_θ1)²).\n"
        "Leading-edge cavitation indicator: the suction peak, and so the required NPSH,\n"
        "grows with W1²/2g."),
    'Outlet Rel. Velocity W2 (hub / tip)': (
        "Relative velocity at the trailing edge (zero exit swirl):\n"
        "W2 = √(Vm2² + U2²).\n"
        "Main cavitation indicator of the outlet region, the lowest-pressure zone of\n"
        "the runner: the required NPSH grows with W2²/2g."),
    'Chord Reynolds W2.c/nu (hub / tip)': (
        "Chord Reynolds number Re = W2 · c / ν, with ν = 1.0e-6 m²/s (water at 20 °C).\n"
        "Values above about 5e5 mean a fully turbulent boundary layer, the normal regime\n"
        "of hydraulic runners and the one assumed by the profile data."),
}


# =============================================================================
# VIEW CUBE (clickable navigation cube, bottom-right corner of each viewport)
# =============================================================================
class ViewCube:
    """Clickable orientation cube drawn in the bottom-right corner of a
    pyvista viewport, in the spirit of the view cubes found in CAD packages.

    * Faces  -> standard orthographic views (Front, Back, Left, Right,
      Top, Bottom). Front is seen from +X and Right from +Y, so the
      default isometric view (from +X+Y+Z) shows Front, Right and Top;
      Top looks down the -Z axis (plan view).
    * Edges  -> 45 deg views between the two adjacent faces.
    * Corners-> isometric views.

    The cube lives in its own overlay renderer (layer 1) that is NOT
    interactive, so it never steals the normal mouse rotation, and it is
    not touched by plotter.clear(). Its camera follows the main camera.
    The world Z axis is always kept as the "up" vector, consistently with
    the terrain interaction style used by the application, so pure top /
    bottom views are taken 0.3 deg off the axis (visually identical).
    """

    SIZE_PX = 104          # side of the square overlay viewport, in pixels
    MARGIN_PX = 6
    SPLIT = 0.30           # |coord| above this (cube half-side 0.5) = edge/corner zone
    MAX_ELEV_DEG = 89.7
    ANIM_STEPS = 14
    ANIM_MS = 15

    def __init__(self, plotter, dark=True):
        self.plotter = plotter
        self.ren_win = plotter.ren_win
        self.iren = plotter.iren.interactor
        self._hover = None
        self._anim_timer = None

        self.ren_win.SetNumberOfLayers(max(2, self.ren_win.GetNumberOfLayers()))
        self.renderer = vtkRenderer()
        self.renderer.SetLayer(1)
        self.renderer.InteractiveOff()
        self.renderer.SetViewport(0.85, 0.0, 1.0, 0.2)
        self.ren_win.AddRenderer(self.renderer)

        self._build_geometry()
        self.set_theme(dark)

        self.picker = vtkCellPicker()
        self.picker.SetTolerance(0.0005)
        self.picker.PickFromListOn()
        self.picker.AddPickList(self.cube_actor)

        # Keep the overlay camera + viewport in sync before every render
        plotter.renderer.AddObserver('StartEvent', self._sync)
        self._press_tag = self.iren.AddObserver('LeftButtonPressEvent', self._on_press, 10.0)
        self.iren.AddObserver('MouseMoveEvent', self._on_move, 10.0)
        self.iren.AddObserver('LeaveEvent', self._on_leave, 10.0)

    # ------------------------------------------------------------------
    def _build_geometry(self):
        h, s = 0.5, self.SPLIT
        cuts = [-h, -s, s, h]
        pts, quads, regions = [], [], []
        # Each face is split into 3x3 patches: centre = face, sides = edges,
        # corners = corners (Solid Edge / ViewCube layout).
        for axis in range(3):
            u_ax, v_ax = [a for a in range(3) if a != axis]
            for sign in (-1.0, 1.0):
                for i in range(3):
                    for j in range(3):
                        quad = []
                        for (a, b) in ((0, 0), (1, 0), (1, 1), (0, 1)):
                            p = [0.0, 0.0, 0.0]
                            p[axis] = sign * h
                            p[u_ax] = cuts[i + a]
                            p[v_ax] = cuts[j + b]
                            quad.append(len(pts))
                            pts.append(p)
                        if sign < 0:
                            quad = quad[::-1]          # outward normals
                        quads.append(quad)
                        key = [0, 0, 0]
                        key[axis] = int(sign)
                        key[u_ax] = (-1, 0, 1)[i]
                        key[v_ax] = (-1, 0, 1)[j]
                        regions.append(tuple(key))
        faces = np.hstack([[4] + q for q in quads]).astype(np.int64)
        self.mesh = pv.PolyData(np.array(pts, dtype=float), faces)
        self.regions = regions
        self.mesh.cell_data['rgb'] = np.zeros((len(quads), 3), dtype=np.uint8)

        mapper = vtkPolyDataMapper()
        mapper.SetInputData(self.mesh)
        mapper.SetScalarModeToUseCellData()
        mapper.SelectColorArray('rgb')
        mapper.SetColorModeToDirectScalars()
        mapper.ScalarVisibilityOn()
        self.cube_actor = vtkActor()
        self.cube_actor.SetMapper(mapper)
        prop = self.cube_actor.GetProperty()
        prop.SetAmbient(0.55); prop.SetDiffuse(0.5); prop.SetSpecular(0.0)
        self.renderer.AddActor(self.cube_actor)

        # Outer cube edges
        edges = pv.Cube(x_length=1.0, y_length=1.0, z_length=1.0).extract_feature_edges()
        emap = vtkPolyDataMapper(); emap.SetInputData(edges); emap.ScalarVisibilityOff()
        self.edge_actor = vtkActor(); self.edge_actor.SetMapper(emap)
        self.edge_actor.GetProperty().SetLineWidth(1.5)
        self.edge_actor.GetProperty().LightingOff()
        self.renderer.AddActor(self.edge_actor)

        # Face labels (3D vector text, cube itself hidden)
        lab = vtkAnnotatedCubeActor()
        lab.SetCubeVisibility(False)
        lab.SetFaceTextScale(0.12)
        lab.SetXPlusFaceText('FRONT');  lab.SetXMinusFaceText('BACK')
        lab.SetYPlusFaceText('RIGHT');  lab.SetYMinusFaceText('LEFT')
        lab.SetZPlusFaceText('TOP');    lab.SetZMinusFaceText('BOTTOM')
        # Side labels read upright with Z up; TOP reads upright in plan view
        # (Front side at the bottom of the screen)
        lab.SetXFaceTextRotation(0)
        lab.SetYFaceTextRotation(0)
        lab.SetZFaceTextRotation(180)
        lab.SetTextEdgesVisibility(False)
        self.label_actor = lab
        self.renderer.AddActor(lab)

    def set_theme(self, dark):
        if dark:
            self.c_face = np.array([0x33, 0x3B, 0x4D]); self.c_zone = np.array([0x2A, 0x31, 0x41])
            edge, text = (0.55, 0.60, 0.70), (0.94, 0.96, 0.97)
        else:
            self.c_face = np.array([0xE4, 0xE8, 0xF0]); self.c_zone = np.array([0xD4, 0xD9, 0xE2])
            edge, text = (0.42, 0.47, 0.55), (0.14, 0.16, 0.22)
        self.c_hover = np.array([0x1F, 0x87, 0xE6])
        self.edge_actor.GetProperty().SetColor(*edge)
        for tp in (self.label_actor.GetXPlusFaceProperty(), self.label_actor.GetXMinusFaceProperty(),
                   self.label_actor.GetYPlusFaceProperty(), self.label_actor.GetYMinusFaceProperty(),
                   self.label_actor.GetZPlusFaceProperty(), self.label_actor.GetZMinusFaceProperty()):
            tp.SetColor(*text)
            tp.SetAmbient(1.0); tp.SetDiffuse(0.0)
        self._recolor()

    def _recolor(self):
        rgb = np.empty((len(self.regions), 3), dtype=np.uint8)
        for k, key in enumerate(self.regions):
            if key == self._hover:
                rgb[k] = self.c_hover
            elif sum(abs(c) for c in key) == 1:
                rgb[k] = self.c_face
            else:
                rgb[k] = self.c_zone
        self.mesh.cell_data['rgb'] = rgb
        self.mesh.Modified()

    # ------------------------------------------------------------------
    def _sync(self, *_):
        w, h = self.ren_win.GetSize()
        if w > 0 and h > 0:
            sx = min(1.0, self.SIZE_PX / w); sy = min(1.0, self.SIZE_PX / h)
            mx = self.MARGIN_PX / w; my = self.MARGIN_PX / h
            self.renderer.SetViewport(1.0 - sx - mx, my, 1.0 - mx, my + sy)
        main = self.plotter.renderer.GetActiveCamera()
        dop = np.array(main.GetDirectionOfProjection(), dtype=float)
        n = np.linalg.norm(dop)
        if n == 0:
            return
        cam = self.renderer.GetActiveCamera()
        cam.SetFocalPoint(0.0, 0.0, 0.0)
        cam.SetPosition(*(-dop / n * 4.2))
        cam.SetViewUp(*main.GetViewUp())
        cam.SetViewAngle(30.0)
        self.renderer.ResetCameraClippingRange()

    def _pick(self):
        x, y = self.iren.GetEventPosition()
        x0, y0, x1, y1 = self.renderer.GetViewport()
        w, h = self.ren_win.GetSize()
        if not (x0 * w <= x <= x1 * w and y0 * h <= y <= y1 * h):
            return None
        if self.picker.Pick(x, y, 0, self.renderer) and self.picker.GetCellId() >= 0:
            return self.regions[self.picker.GetCellId()]
        return None

    def _on_move(self, obj, event):
        key = self._pick()
        if key != self._hover:
            self._hover = key
            self._recolor()
            self.ren_win.Render()

    def _on_leave(self, obj, event):
        if self._hover is not None:
            self._hover = None
            self._recolor()
            self.ren_win.Render()

    def _on_press(self, obj, event):
        key = self._pick()
        if key is None:
            return
        # Swallow the click so the terrain style does not start a rotation
        cmd = obj.GetCommand(self._press_tag)
        if cmd is not None:
            cmd.SetAbortFlag(1)
        self.go_to(np.array(key, dtype=float))

    # ------------------------------------------------------------------
    def go_to(self, view_dir):
        """Animate the main camera so that it looks from direction
        `view_dir` (camera position relative to the focal point)."""
        cam = self.plotter.renderer.GetActiveCamera()
        fp = np.array(cam.GetFocalPoint()); pos = np.array(cam.GetPosition())
        dist = np.linalg.norm(pos - fp)
        if dist == 0:
            return

        def az_el(v):
            v = v / np.linalg.norm(v)
            return np.degrees(np.arctan2(v[1], v[0])), np.degrees(np.arcsin(np.clip(v[2], -1, 1)))

        az0, el0 = az_el(pos - fp)
        if abs(view_dir[0]) < 1e-9 and abs(view_dir[1]) < 1e-9:
            az1 = 0.0                                      # plan views: Front side at the bottom
            el1 = np.sign(view_dir[2]) * self.MAX_ELEV_DEG
        else:
            az1, el1 = az_el(view_dir)
            el1 = float(np.clip(el1, -self.MAX_ELEV_DEG, self.MAX_ELEV_DEG))
        daz = (az1 - az0 + 180.0) % 360.0 - 180.0         # shortest way round

        if self._anim_timer is not None:
            self._anim_timer.stop()
        steps = self.ANIM_STEPS
        state = {'k': 0}

        def step():
            state['k'] += 1
            t = state['k'] / steps
            t = 0.5 - 0.5 * np.cos(np.pi * t)             # ease in / out
            a = np.radians(az0 + daz * t); e = np.radians(el0 + (el1 - el0) * t)
            d = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
            cam.SetPosition(*(fp + dist * d))
            cam.SetFocalPoint(*fp)
            cam.SetViewUp(0.0, 0.0, 1.0)
            cam.OrthogonalizeViewUp()
            self.plotter.renderer.ResetCameraClippingRange()
            self.ren_win.Render()
            if state['k'] >= steps:
                self._anim_timer.stop()

        self._anim_timer = QTimer()
        self._anim_timer.timeout.connect(step)
        self._anim_timer.start(self.ANIM_MS)


class KaplanDeriaz3DApp(QMainWindow):
    """Main application window: a three-tab parameter panel on the left
    (General / Hydrofoil-Mesh / Export) driving a dual PyVista 3D viewer
    and a results table on the right. See compute_turbine() for the
    top-level orchestration that ties the math core above to the GUI, and
    _render() for how the computed backbone is turned into a 3D display."""

    def __init__(self):
        super().__init__()
        self.setWindowTitle("KaplanDeriaz3D - Hydraulic Turbine Blade Designer (Professional Edition)")
        self.resize(1720, 1020)

        # --- State / computed geometry ---
        self.is_computed = False
        self.X_mid = self.Y_mid = self.Z_mid = None
        self.X_sol_ext = self.Y_sol_ext = self.Z_sol_ext = None
        self.X_sol_int = self.Y_sol_int = self.Z_sol_int = None
        self.radius_vec = self.beta1_deg = self.beta2_deg = None
        self.Z_optimo_current = None
        self.R_color = None
        self.last_is_kaplan = True
        self.last_backbone = None
        self._has_rendered_once = False
        self.dark_mode = False

        self._build_menu_bar()
        self._build_ui()
        self._build_status_bar()
        self.apply_theme(dark=True)
        self.on_turbine_type_change()
        self.on_profile_type_change()

    # -------------------------------------------------------------------
    # MENU BAR (File / View / Help)
    # -------------------------------------------------------------------
    def _build_menu_bar(self):
        menubar = self.menuBar()

        menu_file = menubar.addMenu("&File")
        act_save_cfg = QAction("Save Configuration...", self)
        act_save_cfg.triggered.connect(self.save_configuration)
        menu_file.addAction(act_save_cfg)
        act_load_cfg = QAction("Load Configuration...", self)
        act_load_cfg.triggered.connect(self.load_configuration)
        menu_file.addAction(act_load_cfg)
        menu_file.addSeparator()
        act_reset_defaults = QAction("Reset to Defaults", self)
        act_reset_defaults.triggered.connect(self.reset_to_defaults)
        menu_file.addAction(act_reset_defaults)
        menu_file.addSeparator()
        act_export_cad = QAction("Export CAD Geometry...", self)
        act_export_cad.triggered.connect(self.export_cad)
        menu_file.addAction(act_export_cad)
        act_export_xlsx = QAction("Export Blade Angles (Excel)...", self)
        act_export_xlsx.triggered.connect(self.export_excel)
        menu_file.addAction(act_export_xlsx)
        menu_file.addSeparator()
        act_close = QAction("Close", self)
        act_close.triggered.connect(self.close)
        menu_file.addAction(act_close)

        menu_view = menubar.addMenu("&View")
        act_reset_view = QAction("Reset 3D View", self)
        act_reset_view.triggered.connect(self.reset_3d_view)
        menu_view.addAction(act_reset_view)
        act_copy_table = QAction("Copy Results Table", self)
        act_copy_table.triggered.connect(self.copy_results_to_clipboard)
        menu_view.addAction(act_copy_table)
        menu_view.addSeparator()

        self.act_light_mode = QAction("Light Mode", self, checkable=True)
        self.act_light_mode.triggered.connect(lambda: self.apply_theme(dark=False))
        menu_view.addAction(self.act_light_mode)
        self.act_dark_mode = QAction("Dark Mode", self, checkable=True)
        self.act_dark_mode.setChecked(True)
        self.act_dark_mode.triggered.connect(lambda: self.apply_theme(dark=True))
        menu_view.addAction(self.act_dark_mode)

        menu_help = menubar.addMenu("&Help")
        act_about = QAction("About KaplanDeriaz3D...", self)
        act_about.triggered.connect(self.show_about)
        menu_help.addAction(act_about)

    # -------------------------------------------------------------------
    # THEME (Light / Dark)
    # -------------------------------------------------------------------
    def apply_theme(self, dark):
        self.dark_mode = dark
        self.setStyleSheet(APP_STYLESHEET_DARK if dark else APP_STYLESHEET_LIGHT)
        self.act_dark_mode.setChecked(dark)
        self.act_light_mode.setChecked(not dark)

        panel_color = "#232837" if dark else "#FFFFFF"
        border_color = "#333B4D" if dark else "#DDE2EA"

        # Refresh the outer render container
        self.renders_container.setStyleSheet(
            f"background-color: {panel_color}; border: 1px solid {border_color}; border-radius: 0px;")

        # --- Always refresh the 3D viewport backgrounds when the theme changes ---
        if hasattr(self, 'plotter_mid') and hasattr(self, 'plotter_solid'):
            self.plotter_mid.set_background(self._plot_bg_color())
            self.plotter_solid.set_background(self._plot_bg_color())
        for cube in getattr(self, 'view_cubes', []):
            cube.set_theme(dark)

        # If geometry has already been computed, re-render so the 3D
        # viewers (background, text, colorbar) pick up the new theme.
        if getattr(self, '_results_rows', None):
            self._fill_results_table()
        if self.is_computed and self.last_backbone is not None:
            self._render(self.last_backbone, self.last_is_kaplan)
        else:
            # Force a visual refresh even if the scene is still empty
            self.plotter_mid.render()
            self.plotter_solid.render()

    def _plot_bg_color(self):
        return '#232837' if self.dark_mode else 'white'

    def _plot_text_color(self):
        return 'white' if self.dark_mode else 'black'

    # -------------------------------------------------------------------
    # STATUS BAR
    # -------------------------------------------------------------------
    def _build_status_bar(self):
        status = QStatusBar()
        self.setStatusBar(status)
        self.status_label = QLabel("Ready. Set your parameters and press COMPUTE.")
        self.last_computed_label = QLabel("")
        status.addWidget(self.status_label, stretch=1)
        status.addPermanentWidget(self.last_computed_label)

    def _set_status(self, text, kind='info'):
        colors = {'info': '#4A5468', 'busy': '#1B76C9', 'ok': '#1C7C33', 'error': '#B3261E'}
        if self.dark_mode:
            colors = {'info': '#ABB2C4', 'busy': '#6EB3FF', 'ok': '#59D67C', 'error': '#FF8A80'}
        self.status_label.setStyleSheet(f"color: {colors.get(kind, colors['info'])}; font-weight: 600;")
        self.status_label.setText(text)

    # -------------------------------------------------------------------
    # UI CONSTRUCTION
    # -------------------------------------------------------------------
    def _build_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        outer_layout = QVBoxLayout(central)
        outer_layout.setContentsMargins(0, 0, 0, 0)
        outer_layout.setSpacing(0)

        # ---- Header (banner) ----
        # QFrame is used instead of QWidget: QFrame reliably paints its
        # background from the stylesheet across platforms/Windows styles,
        # whereas a plain QWidget can sometimes fail to paint the QSS
        # "background-color" (even with WA_StyledBackground enabled)
        # depending on the active system style.
        header = QFrame()
        header.setObjectName("HeaderBanner")
        header.setAttribute(Qt.WA_StyledBackground, True)
        header.setFrameShape(QFrame.NoFrame)
        header_layout = QVBoxLayout(header)
        header_layout.setContentsMargins(18, 8, 18, 8)
        header_layout.setSpacing(1)
        title_lbl = QLabel("KaplanDeriaz3D - Hydraulic Turbine Blade Designer")
        title_lbl.setObjectName("HeaderTitle")
        subtitle_lbl = QLabel(
            "Solid Turbine Designer with CAD / Excel Export - Kaplan (Axial) & Deriaz (Diagonal) Runners")
        subtitle_lbl.setObjectName("HeaderSubtitle")
        header_layout.addWidget(title_lbl)
        header_layout.addWidget(subtitle_lbl)
        outer_layout.addWidget(header)

        content = QWidget()
        main_layout = QHBoxLayout(content)
        main_layout.setContentsMargins(8, 8, 8, 6)
        outer_layout.addWidget(content, stretch=1)

        # ---- Left column: tabs (fixed width, not draggable) ----
        # A generous fixed width is used instead of a QSplitter so the
        # parameters panel can never be accidentally narrowed and truncate
        # text (e.g. "Chord Stations (dz/dgamma/ds):").
        self.tabs = QTabWidget()
        self.tabs.setFixedWidth(520)
        main_layout.addWidget(self.tabs)

        self._build_tab_general()
        self._build_tab_hydro()
        self._build_tab_export()

        # ---- Right column: PyVista renders + results table ----
        right = QWidget()
        right_layout = QVBoxLayout(right)
        main_layout.addWidget(right, stretch=1)

        # Small toolbar above the renders (title + Reset View button)
        renders_toolbar = QHBoxLayout()
        renders_title = QLabel("3D Visualization")
        f = renders_title.font(); f.setBold(True); f.setPointSize(f.pointSize() + 1)
        renders_title.setFont(f)
        renders_toolbar.addWidget(renders_title)
        renders_toolbar.addStretch()
        self.btn_reset_view = QPushButton(" Reset 3D View")
        self.btn_reset_view.setObjectName("SecondaryBtn")
        self.btn_reset_view.setToolTip(
            "Restores the default camera position on both 3D viewports\n"
            "without recomputing any geometry.")
        self.btn_reset_view.clicked.connect(self.reset_3d_view)
        renders_toolbar.addWidget(self.btn_reset_view)
        right_layout.addLayout(renders_toolbar)

        # Horizontal container for the two PyVista 3D viewers
        self.renders_container = QFrame()
        self.renders_container.setAttribute(Qt.WA_StyledBackground, True)
        self.renders_container.setFrameShape(QFrame.NoFrame)
        renders_layout = QHBoxLayout(self.renders_container)
        renders_layout.setContentsMargins(0, 0, 0, 0)

        # Viewer 1: Mean surface
        self.plotter_mid = QtInteractor(self.renders_container)
        self.plotter_mid.set_background(self._plot_bg_color())
        renders_layout.addWidget(self.plotter_mid)

        # Viewer 2: Solid blade profile
        self.plotter_solid = QtInteractor(self.renders_container)
        self.plotter_solid.set_background(self._plot_bg_color())
        renders_layout.addWidget(self.plotter_solid)

        # Constrain mouse rotation to azimuth (left/right) and elevation
        # (up/down) only, with a fixed "up" vector (world Z axis) - this
        # prevents the camera from ever tilting/rolling the horizon.
        # Note: the exact keyword arguments accepted by enable_terrain_style()
        # differ across pyvista versions, so call it defensively.
        for plotter in (self.plotter_mid, self.plotter_solid):
            try:
                plotter.enable_terrain_style(mouse_wheel_zooming=True)
            except TypeError:
                plotter.enable_terrain_style()
            try:
                self._set_default_camera_view(plotter)
            except Exception:
                pass  # Empty scene; camera will be set properly on first compute.

        # Clickable view cubes (bottom-right corner of each viewport)
        self.view_cubes = [ViewCube(p, dark=getattr(self, 'dark_mode', True))
                           for p in (self.plotter_mid, self.plotter_solid)]

        # The render area height is managed by _fit_render_area(): each
        # viewport is kept square (height = half the container width) as
        # long as the results table below keeps a usable minimum height.
        self.renders_container.setStyleSheet(
            f"background-color: {self._plot_bg_color()}; border: 1px solid #333B4D; border-radius: 0px;")
        right_layout.addWidget(self.renders_container)

        # Bottom results table: grouped in sections, alternating rows, and a
        # tooltip on every row explaining the parameter (RESULT_TOOLTIPS).
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(['Parameter', 'Value'])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self.table.horizontalHeader().setDefaultAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        self.table.horizontalHeader().setHighlightSections(False)
        self.table.verticalHeader().setDefaultSectionSize(26)
        self.table.verticalHeader().setVisible(False)
        self.table.setShowGrid(False)
        self.table.setAlternatingRowColors(True)
        self.table.setSelectionMode(QTableWidget.NoSelection)
        self.table.setFocusPolicy(Qt.NoFocus)
        self.table.setMouseTracking(True)
        self.table.setMinimumHeight(TABLE_MIN_HEIGHT)
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.table.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        right_layout.addWidget(self.table, stretch=1)

        self._results_rows = []
        self._right_panel = right
        right.installEventFilter(self)

    def eventFilter(self, obj, event):
        if obj is getattr(self, '_right_panel', None) and event.type() == QEvent.Resize:
            self._fit_render_area()
        return super().eventFilter(obj, event)

    def _fit_render_area(self):
        """Keeps each of the two 3D viewports at least square (height =
        width), as long as the results table keeps TABLE_MIN_HEIGHT; on
        shorter screens the viewports get all the height that is left."""
        right = self._right_panel
        lay = right.layout()
        m = lay.contentsMargins()
        width = right.width() - m.left() - m.right()
        toolbar_h = lay.itemAt(0).sizeHint().height()
        free_h = (right.height() - m.top() - m.bottom() - toolbar_h
                  - 2 * lay.spacing() - TABLE_MIN_HEIGHT)
        square_h = width // 2
        self.renders_container.setFixedHeight(int(max(RENDER_MIN_HEIGHT, min(square_h, free_h))))

    def _fill_results_table(self):
        """Writes self._results_rows into the results table. Entries are
        (name, value) pairs or ('__section__', title) section headers."""
        dark = self.dark_mode
        sec_bg = QColor('#1A2133' if dark else '#E8EEF7')
        sec_fg = QColor('#8BBFEE' if dark else '#14406E')
        name_fg = QColor('#B4BFD3' if dark else '#4A5468')
        val_fg = QColor('#FFFFFF' if dark else '#14233A')
        sec_font = QFont(self.table.font())
        sec_font.setBold(True)
        sec_font.setPointSizeF(max(7.5, sec_font.pointSizeF() - 1.0))
        sec_font.setLetterSpacing(QFont.AbsoluteSpacing, 1.6)
        val_font = QFont(self.table.font())
        val_font.setWeight(QFont.DemiBold)

        self.table.clearSpans()
        self.table.setRowCount(len(self._results_rows))
        for row, (name, value) in enumerate(self._results_rows):
            if name == '__section__':
                item = QTableWidgetItem(value.upper())
                item.setFlags(Qt.ItemIsEnabled)
                item.setFont(sec_font)
                item.setForeground(sec_fg)
                item.setBackground(sec_bg)
                self.table.setItem(row, 0, item)
                self.table.setItem(row, 1, QTableWidgetItem(''))
                self.table.item(row, 1).setFlags(Qt.ItemIsEnabled)
                self.table.item(row, 1).setBackground(sec_bg)
                self.table.setSpan(row, 0, 1, 2)
                continue
            tip = RESULT_TOOLTIPS.get(name, '')
            item_param = QTableWidgetItem(str(name))
            item_val = QTableWidgetItem(str(value))
            item_param.setForeground(name_fg)
            item_val.setForeground(val_fg)
            item_val.setFont(val_font)
            for it in (item_param, item_val):
                it.setFlags(Qt.ItemIsEnabled)
                if tip:
                    it.setToolTip(tip)
            self.table.setItem(row, 0, item_param)
            self.table.setItem(row, 1, item_val)

    # -------------------------------------------------------------------
    # TAB 1: GENERAL PARAMETERS
    # -------------------------------------------------------------------
    def _build_tab_general(self):
        tab = QWidget()
        self.tabs.addTab(tab, " General ")
        outer = QVBoxLayout(tab)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        outer.addWidget(scroll)

        container = QWidget()
        scroll.setWidget(container)
        layout = QVBoxLayout(container)
        layout.setSpacing(6)
        self._general_container = container  # needed to force a relayout when
        # switching turbine type (Kaplan/Deriaz geometry panels have a
        # different number of rows), so the Compute button and everything
        # below it stays reachable via the scrollbar instead of getting
        # visually stuck off the bottom of the visible area.

        # --- Group: Design Parameters ---
        group = QGroupBox(" Design Parameters ")
        grid = QGridLayout(group)
        grid.setVerticalSpacing(4)

        r = 0
        self.combo_type = QComboBox()
        self.combo_type.addItems(['Kaplan (Axial)', 'Deriaz (Diagonal)'])
        self.combo_type.currentIndexChanged.connect(self.on_turbine_type_change)
        add_row(grid, r, 'Turbine Type:', self.combo_type, bold=False, tooltip=(
            "Hydraulic Turbine Type:\n"
            "- Kaplan (Axial): Purely axial flow. Optimal for low heads (Hn < 40 m) and large flow rates.\n"
            "- Deriaz (Diagonal): Diagonal/mixed flow. Ideal for medium heads (40 m < Hn < 200 m) "
            "and reversible pumped storage."))

        r += 1
        self.spin_rpm = make_double_spin(450, 1, 10000, decimals=1, step=10)
        add_row(grid, r, 'Rotational Speed (RPM):', self.spin_rpm, tooltip=(
            "Runner Rotational Speed (N in RPM):\n"
            "- Sets the angular speed of the shaft (\u03C9 = 2\u03C0N/60).\n"
            "- Directly impacts the inlet and outlet velocity triangles by altering the peripheral "
            "speed (u = \u03C9\u00B7r).\n"
            "- Must synchronize with the grid frequency according to the generator pole pairs."))

        r += 1
        self.combo_rot = QComboBox()
        self.combo_rot.addItems(['Counter-Clockwise (Standard)', 'Clockwise'])
        add_row(grid, r, 'Rotation Direction:', self.combo_rot, tooltip=(
            "Runner Direction of Rotation:\n"
            "- Counter-Clockwise (Standard): Standard for most turbines when viewed from above.\n"
            "- Clockwise: Inverts blade kinematic orientation and tangential flow components."))

        r += 1
        self.spin_q0 = make_double_spin(12, 0.01, 10000, decimals=2, step=0.5)
        add_row(grid, r, 'Flow Rate Q0 (m3/s):', self.spin_q0, tooltip=(
            "Nominal Volumetric Flow Rate (Q0):\n"
            "- Total volume of water passing through the runner per second.\n"
            "- Along with the flow area, it determines the meridian flow velocity "
            "(Vm = Q_effective / A_flow), fixing the streamline slopes."))

        r += 1
        self.spin_hn = make_double_spin(15, 0.1, 2000, decimals=2, step=1)
        add_row(grid, r, 'Net Head Hn (m):', self.spin_hn, tooltip=(
            "Net Head / Effective Head (Hn):\n"
            "- Specific energy available per unit weight of fluid between turbine inlet and outlet.\n"
            "- Governs total hydraulic power available (Ph = \u03C1\u00B7g\u00B7Q0\u00B7Hn) and the "
            "tangential velocity V\u03B8 for all streamlines."))

        r += 1
        self.spin_g = make_double_spin(9.81, 1.0, 20.0, decimals=2, step=0.01)
        add_row(grid, r, 'Gravity g (m/s2):', self.spin_g,
                tooltip="Local gravitational acceleration (typically 9.81 m/s^2).")

        r += 1
        self.spin_rho = make_double_spin(1000, 1.0, 10000.0, decimals=2, step=1)
        add_row(grid, r, 'Water density rho (kg/m^3):', self.spin_rho,
                tooltip="Water liquid density (typically 1000 kg/m^3).")

        r += 1
        self.spin_eta_h = make_double_spin(0.90, 0.1, 1.0, decimals=2, step=0.01)
        add_row(grid, r, 'Hydraulic Eff. (eta_h):', self.spin_eta_h, tooltip=(
            "Hydraulic Efficiency (\u03B7_h):\n"
            "- Evaluates head losses due to friction, boundary layer separation, and inlet shock.\n"
            "- Modifies effective Eulerian head transferred to the shaft: H_euler = Hn \u00B7 \u03B7_h."))

        r += 1
        self.spin_eta_v = make_double_spin(0.96, 0.1, 1.0, decimals=2, step=0.01)
        add_row(grid, r, 'Volumetric Eff. (eta_v):', self.spin_eta_v, tooltip=(
            "Volumetric Efficiency (\u03B7_v):\n"
            "- Quantifies leakage losses through peripheral tip/hub clearances.\n"
            "- Effective flow rate performing useful work: Q_effective = Q0 \u00B7 \u03B7_v."))

        r += 1
        self.spin_eta_o = make_double_spin(0.98, 0.1, 1.0, decimals=2, step=0.01)
        add_row(grid, r, 'Mechanical Eff. (eta_m):', self.spin_eta_o, tooltip=(
            "Mechanical Efficiency (\u03B7_m):\n"
            "- Accounts for mechanical friction losses in bearings, seals, and shaft components.\n"
            "- Total Turbine Efficiency: \u03B7_total = \u03B7_h \u00B7 \u03B7_v \u00B7 \u03B7_m."))

        r += 1
        self.spin_sigma = make_double_spin(1.25, 0.5, 3.0, decimals=2, step=0.05)
        add_row(grid, r, 'Solidity (sigma):', self.spin_sigma, tooltip=(
            "Runner Solidity (\u03C3 = Lc / t):\n"
            "- Ratio between mean blade chord (Lc) and tangential pitch (t = 2\u03C0r / Z).\n"
            "- DIRECT BLADE IMPACT: Higher solidity (\u03C3) requires more blades (Z) or longer chords "
            "to distribute hydrodynamic loading.\n"
            "- High values (\u03C3 > 1.3) mitigate cavitation risk but increase viscous friction losses."))

        r += 1
        self.combo_interp = QComboBox()
        self.combo_interp.addItems([
            'Cubic (Standard)', 'Linear (Uniform)', 'Cosine (Smooth)',
            'Inlet Loaded (Attack)', 'Outlet Loaded (Discharge)'])
        add_row(grid, r, 'Interpolation Scheme:', self.combo_interp, tooltip=(
            "Blade-Particle Beta Angle Distribution Law (Pressure distribution along chord):\n"
            "- Cubic (Standard): Smooth distribution. Peak hydrodynamic pressure located around "
            "30-40% of chord length.\n"
            "- Linear (Uniform): Constant angle gradient. Pressure is distributed uniformly along "
            "the profile.\n"
            "- Cosine (Smooth): Ultra-smooth transition near leading/trailing edges. Minimizes "
            "localized cavitation spikes.\n"
            "- Inlet Loaded: Steeper deflection at the entry. Maximum pressure zone at the leading "
            "edge (ideal for clean, shock-free flow entry).\n"
            "- Outlet Loaded: Steeper curvature towards the exit. Maximum pressure zone at the "
            "trailing edge (maximizes energy transfer before discharge)."))

        layout.addWidget(group)

        # --- Group: Kaplan Geometry ---
        self.group_kaplan = QGroupBox("Kaplan Geometry")
        kg = QGridLayout(self.group_kaplan)
        self.spin_rhub = make_double_spin(0.30, 0.01, 50, decimals=3, step=0.01)
        self.spin_rtip = make_double_spin(0.65, 0.01, 50, decimals=3, step=0.01)
        self.spin_lz = make_double_spin(0.35, 0.01, 20, decimals=3, step=0.01)
        add_row(kg, 0, 'Hub Radius R_hub (m):', self.spin_rhub,
                tooltip="Hub / Central core radius of the Kaplan turbine in meters.")
        add_row(kg, 1, 'Tip Radius R_tip (m):', self.spin_rtip,
                tooltip="Outer peripheral radius (Blade Tip) in meters.")
        add_row(kg, 2, 'Axial Length L_z (m):', self.spin_lz,
                tooltip="Projected longitudinal/axial length of the runner along the Z-axis.")
        layout.addWidget(self.group_kaplan)

        # --- Group: Deriaz Geometry ---
        self.group_deriaz = QGroupBox("Deriaz Geometry")
        dg = QGridLayout(self.group_deriaz)
        self.spin_re_int = make_double_spin(2.00, 0.01, 100, decimals=3, step=0.05)
        self.spin_re_ext = make_double_spin(2.60, 0.01, 100, decimals=3, step=0.05)
        self.spin_gamma1 = make_double_spin(30.0, 0.0, 89.0, decimals=1, step=1)
        self.spin_gamma2 = make_double_spin(60.0, 0.0, 89.0, decimals=1, step=1)
        add_row(dg, 0, 'Inner Sph. Rad. Re_int:', self.spin_re_int,
                tooltip="Inner spherical radius for the Deriaz hub dome.")
        add_row(dg, 1, 'Outer Sph. Rad. Re_ext:', self.spin_re_ext,
                tooltip="Outer spherical radius for the diagonal outer casing.")
        add_row(dg, 2, 'Inlet Angle gamma1 (deg):', self.spin_gamma1, tooltip=(
            "Inlet Cone Angle (\u03B31 in degrees):\n"
            "- Angle of the surface of revolution at the leading edge relative to the axis of rotation.\n"
            "- Alters 3D spatial orientation and meridian velocity vector component at inlet."))
        add_row(dg, 3, 'Outlet Angle gamma2 (deg):', self.spin_gamma2, tooltip=(
            "Outlet Cone Angle (\u03B32 in degrees):\n"
            "- Slope angle of the flow surface at the trailing edge relative to the axis.\n"
            "- Controls outlet flow divergence entering the draft tube."))
        layout.addWidget(self.group_deriaz)
        layout.addStretch()

        # --- Compute button ---
        # Deliberately placed OUTSIDE the QScrollArea (added to `outer`, the
        # tab's own layout, not to the scrollable `layout`) so it is always
        # fully visible regardless of how tall the parameter groups above it
        # get (Kaplan has 3 geometry rows, Deriaz has 4) - this avoids any
        # dependency on scroll-area relayout timing.
        self.btn_compute = QPushButton("COMPUTE SOLID 3D BLADE DESIGN")
        self.btn_compute.setObjectName("ComputeBtn")
        self.btn_compute.setFont(QFont("Segoe UI", 10, QFont.Bold))
        self.btn_compute.setToolTip("Runs the full hydraulic + geometric solver and regenerates\nthe 3D blade preview with the current parameters (Ctrl+Enter).")
        self.btn_compute.clicked.connect(self.compute_turbine)
        self.btn_compute.setShortcut(QKeySequence("Ctrl+Return"))
        outer.addWidget(self.btn_compute)

    # -------------------------------------------------------------------
    # TAB 2: HYDROFOIL PROFILE AND MESH
    # -------------------------------------------------------------------
    def _build_tab_hydro(self):
        tab = QWidget()
        self.tabs.addTab(tab, " Hydrofoil / mesh ")
        outer = QVBoxLayout(tab)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        outer.addWidget(scroll)

        container = QWidget()
        scroll.setWidget(container)
        layout = QVBoxLayout(container)
        self._hydro_container = container

        # --- Group: Hydrofoil Profile Design ---
        group = QGroupBox("Hydrofoil Profile Design")
        group.setObjectName("HydrofoilGroup")
        ag = QGridLayout(group)

        self.combo_naca = QComboBox()
        self.combo_naca.addItems([
            'NACA 00XX (Standard Symmetric)',
            'Customized (4-Digit NACA Series)',
            'Reversible Hydrofoil (Pump-Turbine)',
            'Anti-Cavitation (Flat Pressure)',
            'Low-Torque S-Camber'])
        self.combo_naca.setCurrentText('Reversible Hydrofoil (Pump-Turbine)')
        self.combo_naca.currentIndexChanged.connect(self.on_profile_type_change)
        add_row(ag, 0, 'Hydrofoil Profile:', self.combo_naca, bold=False, tooltip=(
            "Hydrofoil Formulations:\n"
            "1. NACA 00XX: Uncambered (yc=0) | Standard NACA 4-digit thickness yt(x).\n"
            "2. Customized: Parametric m & p interpolation from hub to tip "
            "(m_factor = (1-r*)^1.5). Piecewise parabolic yc(x) with standard yt(x).\n"
            "3. Reversible: Pure symmetric ellipse (yc=0) | yt = t_c\u00B7\u221A(x\u00B7(1-x)).\n"
            "4. Anti-Cavitation: High forward camber | yt = 2.6896\u00B7t_c\u00B7x\u00B7(1-x)^1.5, "
            "yc = (yt/2)\u00B7m_factor.\n"
            "5. Low-Torque S-Camber: Reflexed camber | yc = 0.8\u00B7x\u00B7(1-x)\u00B7(0.5-x)\u00B7m_factor.\n\n"
            "Note: Relative thickness (t_c) scales with the Hub-to-Tip Ratio."))

        self.spin_thickness = make_double_spin(0.085, 0.01, 0.40, decimals=4, step=0.005)
        add_row(ag, 1, 'Max Rel. Thickness (t/c):', self.spin_thickness, tooltip=(
            "Maximum Relative Airfoil Thickness (t/c):\n"
            "- Non-dimensional ratio between max thickness (t) and chord (c).\n"
            "- Higher thickness increases structural stiffness at the hub, but raises drag and "
            "flow separation risk."))

        self.spin_hub_to_tip = make_double_spin(0.65, 0.10, 1.00, decimals=2, step=0.05)
        add_row(ag, 2, 'Hub to Tip Thickness Ratio:', self.spin_hub_to_tip, tooltip=(
            "Hub to Tip Relative Thickness Ratio (t_tip / t_hub):\n"
            "- Ratio between the profile normalized relative thickness at the blade tip and at "
            "the hub/root.\n"
            "- A value of 0.65 means the tip retains 65% of the hub relative thickness "
            "(35% taper loss).\n"
            "- Reduces structural stress from centrifugal forces and improves hydrodynamic "
            "performance near the tip."))

        # Sub-panel: Customized
        self.group_custom = QGroupBox("Customized (4-Digit NACA Series)")
        self.group_custom.setVisible(False)
        cg = QGridLayout(self.group_custom)
        self.spin_m_hub = make_double_spin(2.0, -9.0, 9.0, decimals=1, step=0.5)
        self.spin_p_hub = make_double_spin(4.0, 1.0, 9.0, decimals=1, step=0.5)
        self.spin_m_tip = make_double_spin(0.0, -9.0, 9.0, decimals=1, step=0.5)
        self.spin_p_tip = make_double_spin(4.0, 1.0, 9.0, decimals=1, step=0.5)
        lbl_m_hub = QLabel('m_hub (%):'); lbl_m_hub.setToolTip("Max camber at hub as % of chord (e.g. 2 for 2%).")
        lbl_p_hub = QLabel('p_hub (x10%):'); lbl_p_hub.setToolTip("Location of max camber at hub (e.g. 4 for 40% chord).")
        lbl_m_tip = QLabel('m_tip (%):'); lbl_m_tip.setToolTip("Max camber at tip as % of chord (0 = symmetric).")
        lbl_p_tip = QLabel('p_tip (x10%):'); lbl_p_tip.setToolTip("Location of max camber at tip (e.g. 4 for 40% chord).")
        cg.addWidget(lbl_m_hub, 0, 0); cg.addWidget(self.spin_m_hub, 0, 1)
        cg.addWidget(lbl_p_hub, 0, 2); cg.addWidget(self.spin_p_hub, 0, 3)
        cg.addWidget(lbl_m_tip, 1, 0); cg.addWidget(self.spin_m_tip, 1, 1)
        cg.addWidget(lbl_p_tip, 1, 2); cg.addWidget(self.spin_p_tip, 1, 3)
        ag.addWidget(self.group_custom, 3, 0, 1, 2)

        layout.addWidget(group)

        # --- Groups: Swept Trailing / Leading Edge ---
        # Let the edge position vary along the span instead of being the
        # same on every streamline, i.e. draw the trailing / leading edge as
        # an inclined or curved line in the meridional plane (the way
        # commercial blade-design tools define it: hub and shroud positions
        # plus a blending law). Deriaz: outlet / inlet cone angles gamma2 /
        # gamma1 per sphere. Kaplan: axial position z of the edge per
        # cylinder. Only the pair matching the turbine type is shown.
        physics_note = (
            "  Every streamline is still designed with zero exit swirl at its own trailing edge, so\n"
            "  each one is designed for the same specific work (g·H·η_h).\n"
            "- LIMITATION inside the runner: where hub and tip edges are staggered, some streamlines\n"
            "  have already given up their energy while others have not, so a spanwise pressure\n"
            "  gradient appears and the real meridional velocity redistributes. The model designs each\n"
            "  streamline independently and does not capture this (small incidence errors, secondary\n"
            "  flows). Small offsets are fine; check large ones with CFD (User Guide, section 4.4).\n"
            "- The absolute blade thickness is kept equal to the unswept design (t/c referred to the\n"
            "  unswept hub chord), so the comparison isolates the planform change.")
        law_tip = (
            "Shape of the edge line between hub (s = 0) and tip (s = 1):\n"
            "edge(s) = edge_hub + (edge_tip - edge_hub) · w(s)\n"
            "- Linear: w = s.\n"
            "- Cosine (Smooth): w = 0.5·(1 - cos(πs)); meets hub and shroud perpendicularly.\n"
            "- Hub-Concentrated: w = 1 - (1-s)^2; the change happens mostly near the hub.\n"
            "- Tip-Concentrated: w = s^2; the change happens mostly near the tip.")

        # Deriaz - trailing edge (variable gamma2)
        (self.group_te, self.chk_te, self.spin_te_dhub, self.spin_te_dtip,
         self.combo_te_law, self.lbl_te_preview) = self._build_edge_group(
            "Swept Trailing Edge (Deriaz)",
            "Enable variable outlet angle gamma2 along the span",
            "Swept Trailing Edge (Deriaz):\n"
            "- Off: the trailing edge lies on the single cone gamma2 (a straight ray from the sphere\n"
            "  centre in the meridional view), so the tip chord is much longer than the hub chord.\n"
            "- On: gamma2 varies from the hub to the tip according to the offsets and law below.\n"
            + physics_note,
            'Hub offset dγ2_hub (deg):', 'Tip offset dγ2_tip (deg):', 0.0, -8.0, 30.0, 1, 1.0,
            "Outlet angle offset at the hub sphere (Re_int): gamma2_hub = gamma2 + dγ2_hub.\n"
            "- Positive: lengthens the hub chord (trailing edge lower on the hub).\n"
            "- CAVITATION WARNING: the spherical channel converges towards the axis, so the meridional\n"
            "  velocity grows with gamma (Vm ~ 1/cos(gamma)). Lengthening the hub moves its trailing\n"
            "  edge into faster flow and raises the hub outlet relative velocity W2, which is usually\n"
            "  already the highest of the runner. Check 'Outlet Rel. Velocity W2' in the results.",
            "Outlet angle offset at the shroud sphere (Re_ext): gamma2_tip = gamma2 + dγ2_tip.\n"
            "- Negative: shortens the tip chord and its wrap angle (less wetted surface and blade\n"
            "  overlap at the periphery, more room to close the blades).\n"
            "- The tip trailing edge moves up (slightly less submergence) and its loading per unit\n"
            "  chord grows; W2 at the tip rises only slightly.",
            law_tip)
        layout.addWidget(self.group_te)

        # Deriaz - leading edge (variable gamma1)
        (self.group_le, self.chk_le, self.spin_le_dhub, self.spin_le_dtip,
         self.combo_le_law, self.lbl_le_preview) = self._build_edge_group(
            "Swept Leading Edge (Deriaz)",
            "Enable variable inlet angle gamma1 along the span",
            "Swept Leading Edge (Deriaz):\n"
            "- Off: every streamline starts on the single cone gamma1.\n"
            "- On: gamma1 varies from the hub to the tip according to the offsets and law below,\n"
            "  so the hub can start at a different cone angle than the tip. The inlet velocity\n"
            "  triangle (U1, Vm1, V_theta1, beta1) is evaluated at each streamline's own leading edge.\n"
            + physics_note,
            'Hub offset dγ1_hub (deg):', 'Tip offset dγ1_tip (deg):', 0.0, 0.0, 30.0, 1, 1.0,
            "Inlet angle offset at the hub sphere (Re_int): gamma1_hub = gamma1 + dγ1_hub.\n"
            "- Positive: the hub leading edge starts later (lower), shortening the hub chord.\n"
            "- Negative: the hub starts earlier (higher), lengthening the hub chord.\n"
            "- Moving it changes U1 = ω·Re·cos(γ1) and Vm1 ~ 1/cos(γ1), hence beta1 and the inlet\n"
            "  relative velocity W1. Check 'Inlet Rel. Velocity W1' in the results.",
            "Inlet angle offset at the shroud sphere (Re_ext): gamma1_tip = gamma1 + dγ1_tip.\n"
            "- Negative: the tip leading edge starts earlier (higher, at a larger radius).\n"
            "- CAVITATION WARNING: a larger leading-edge radius means a larger peripheral speed U1\n"
            "  and a larger inlet relative velocity W1 at the tip, where the leading-edge suction peak\n"
            "  is already the strongest. Check 'Inlet Rel. Velocity W1' in the results.",
            law_tip)
        layout.addWidget(self.group_le)

        # Kaplan - trailing edge (variable z_TE)
        (self.group_kte, self.chk_kte, self.spin_kte_dhub, self.spin_kte_dtip,
         self.combo_kte_law, self.lbl_kte_preview) = self._build_edge_group(
            "Swept Trailing Edge (Kaplan)",
            "Enable variable trailing-edge position z along the span",
            "Swept Trailing Edge (Kaplan):\n"
            "- Off: every streamline ends at the same axial position z = -L_z.\n"
            "- On: the trailing-edge z varies from the hub to the tip according to the offsets and\n"
            "  law below (offsets positive DOWNSTREAM, i.e. lower).\n"
            "- In an axial runner U, the design V_z and the free-vortex swirl do not depend on z, so\n"
            "  the design W1 and W2 are unchanged: only the chords, the blade count and the wetted\n"
            "  area change (see the limitation below for the staggered band).\n"
            + physics_note,
            'Hub offset dz_TE,hub (m):', 'Tip offset dz_TE,tip (m):', 0.0, 0.0, 10.0, 3, 0.01,
            "Trailing-edge offset at the hub cylinder: z_TE,hub = -L_z - dz_TE,hub.\n"
            "- Positive: lengthens the hub chord (trailing edge lower on the hub).\n"
            "- Negative: shortens it.",
            "Trailing-edge offset at the tip cylinder: z_TE,tip = -L_z - dz_TE,tip.\n"
            "- Negative: shortens the tip chord (less wetted surface and blade overlap at the\n"
            "  periphery, where the chord is the longest).\n"
            "- Positive: lengthens it.",
            law_tip)
        layout.addWidget(self.group_kte)

        # Kaplan - leading edge (variable z_LE)
        (self.group_kle, self.chk_kle, self.spin_kle_dhub, self.spin_kle_dtip,
         self.combo_kle_law, self.lbl_kle_preview) = self._build_edge_group(
            "Swept Leading Edge (Kaplan)",
            "Enable variable leading-edge position z along the span",
            "Swept Leading Edge (Kaplan):\n"
            "- Off: every streamline starts at the same axial position z = 0.\n"
            "- On: the leading-edge z varies from the hub to the tip according to the offsets and\n"
            "  law below (offsets positive DOWNSTREAM, i.e. lower), so the hub can start at a\n"
            "  different height than the tip.\n"
            "- In an axial runner U, the design V_z and the free-vortex swirl do not depend on z, so\n"
            "  the design W1 and W2 are unchanged: only the chords, the blade count and the wetted\n"
            "  area change (see the limitation below for the staggered band).\n"
            + physics_note,
            'Hub offset dz_LE,hub (m):', 'Tip offset dz_LE,tip (m):', 0.0, 0.0, 10.0, 3, 0.01,
            "Leading-edge offset at the hub cylinder: z_LE,hub = 0 - dz_LE,hub.\n"
            "- Positive: the hub starts lower (shorter hub chord).\n"
            "- Negative: the hub starts higher (longer hub chord).",
            "Leading-edge offset at the tip cylinder: z_LE,tip = 0 - dz_LE,tip.\n"
            "- Positive: the tip starts lower (shorter tip chord).\n"
            "- Negative: the tip starts higher (longer tip chord).",
            law_tip)
        layout.addWidget(self.group_kle)

        for w in (self.spin_gamma1, self.spin_gamma2, self.spin_lz):
            w.valueChanged.connect(self._update_te_panel)
        self._update_te_panel()

        # --- Group: Advanced Options ---
        group_adv = QGroupBox("Advanced Options (Mesh Resolution)")
        advg = QGridLayout(group_adv)
        self.spin_nradios = make_int_spin(100, 5, 200)
        self.spin_ncuerda = make_int_spin(200, 15, 500)
        add_row(advg, 0, 'Streamlines (N_radii):', self.spin_nradios, tooltip=(
            "Spanwise Mesh Resolution (N_radii):\n"
            "- Number of evaluated radial streamlines from Hub to Tip."))
        add_row(advg, 1, 'Chord Stations (dz/dgamma/ds):', self.spin_ncuerda, tooltip=(
            "Chordwise Profile Resolution (dz/dgamma/ds):\n"
            "- Discretization points along the chord (LE to TE)."))
        layout.addWidget(group_adv)
        layout.addStretch()

        # Compute button placed OUTSIDE the scroll area (see the same
        # pattern/rationale in _build_tab_general) so it is always fully
        # visible regardless of the content height above it.
        self.btn_compute2 = QPushButton("COMPUTE SOLID 3D BLADE DESIGN")
        self.btn_compute2.setObjectName("ComputeBtn")
        self.btn_compute2.setFont(QFont("Segoe UI", 10, QFont.Bold))
        self.btn_compute2.setToolTip("Runs the full hydraulic + geometric solver and regenerates\nthe 3D blade preview with the current parameters.")
        self.btn_compute2.clicked.connect(self.compute_turbine)
        outer.addWidget(self.btn_compute2)

    # -------------------------------------------------------------------
    # TAB 3: EXPORT MANAGER
    # -------------------------------------------------------------------
    def _build_tab_export(self):
        tab = QWidget()
        self.tabs.addTab(tab, " Export ")
        outer = QVBoxLayout(tab)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        outer.addWidget(scroll)

        container = QWidget()
        scroll.setWidget(container)
        layout = QVBoxLayout(container)

        self.group_export = QGroupBox(" Export Manager ")
        self.group_export.setObjectName("ExportGroup")
        exg = QGridLayout(self.group_export)
        self.combo_export_type = QComboBox()
        self.combo_export_type.addItems(['Solid Blade (Full)', 'Mean Surface Only'])
        self.combo_export_format = QComboBox()
        self.combo_export_format.addItems(['STL (*.stl)', 'STEP (*.step / *.stp)', 'IGES (*.igs / *.iges)'])
        self.combo_export_format.setCurrentText('STEP (*.step / *.stp)')   # default export format
        add_row(exg, 0, 'Export Geometry:', self.combo_export_type, tooltip=(
            "Export Geometry Scope:\n"
            "- Solid Blade (Full): watertight extrados/intrados shell with end caps, ready for CAD/3D printing.\n"
            "- Mean Surface Only: single-layer camber surface (thin shell, no thickness)."))
        add_row(exg, 1, 'CAD Format:', self.combo_export_format, tooltip=(
            "CAD File Format:\n"
            "- STL: standard triangulated mesh, widely supported by CAD/CAM/3D-printing software.\n"
            "- STEP (AP214): parametric export with exact B-spline (NURBS) surfaces passing through\n"
            "  every computed point. With OpenCASCADE installed (pip install cadquery-ocp) the blade\n"
            "  is written as a closed B-Rep solid; otherwise as unsewn B-spline surfaces.\n"
            "- IGES (5.3): exact B-spline surfaces (entity 128), readable by any CAD package.\n"
            "STEP / IGES geometry is written in millimetres."))

        # Live indicator of which STEP export mode is available
        if occ_kernel_available():
            kernel_text = ("STEP: closed B-Rep solid (OpenCASCADE kernel detected).\n"
                           "IGES: exact B-spline surfaces.")
        else:
            kernel_text = ("STEP / IGES: exact B-spline surfaces. Install 'cadquery-ocp' (pip)\n"
                           "to export STEP as a closed B-Rep solid.")
        self.lbl_cad_kernel = QLabel(kernel_text)
        self.lbl_cad_kernel.setObjectName("ExportInfoLabel")
        self.lbl_cad_kernel.setWordWrap(True)
        exg.addWidget(self.lbl_cad_kernel, 2, 0, 1, 2)

        self.btn_export_cad = QPushButton("Export CAD Geometry")
        self.btn_export_cad.setObjectName("ExportCadBtn")
        self.btn_export_cad.setEnabled(False)
        self.btn_export_cad.setFont(QFont("Segoe UI", 9, QFont.Bold))
        self.btn_export_cad.setToolTip("Exports the currently computed geometry to STL, STEP or IGES,\naccording to the options selected above.")
        self.btn_export_cad.clicked.connect(self.export_cad)
        exg.addWidget(self.btn_export_cad, 3, 0, 1, 2)

        self.btn_export_excel = QPushButton("Export Blade Angles (Excel)")
        self.btn_export_excel.setObjectName("ExportExcelBtn")
        self.btn_export_excel.setEnabled(False)
        self.btn_export_excel.setFont(QFont("Segoe UI", 9, QFont.Bold))
        self.btn_export_excel.setToolTip("Exports the inlet/outlet blade angle table (Beta1, Beta2)\nper radial station to an .xlsx workbook.")
        self.btn_export_excel.clicked.connect(self.export_excel)
        exg.addWidget(self.btn_export_excel, 4, 0, 1, 2)

        layout.addWidget(self.group_export)

        note = QLabel(
            "Note: geometry must be computed first (General or Hydrofoil / mesh tab) "
            "before these export options become available.")
        note.setWordWrap(True)
        note.setStyleSheet("color: #8A8F99; font-style: italic;")
        layout.addWidget(note)

        layout.addStretch()

    # -------------------------------------------------------------------
    # UI CALLBACKS
    # -------------------------------------------------------------------
    def on_turbine_type_change(self):
        is_kaplan = (self.combo_type.currentText() == 'Kaplan (Axial)')
        self.group_kaplan.setVisible(is_kaplan)
        self.group_deriaz.setVisible(not is_kaplan)
        self._set_edge_groups_visible(is_kaplan)
        if is_kaplan:
            self.spin_rpm.setValue(450); self.spin_q0.setValue(12); self.spin_hn.setValue(15)
            self.spin_eta_h.setValue(0.90); self.spin_eta_v.setValue(0.96); self.spin_eta_o.setValue(0.98)
            self.spin_sigma.setValue(1.25)
            self.spin_thickness.setValue(0.085)
            self.combo_naca.setCurrentText('NACA 00XX (Standard Symmetric)')
        else:
            self.spin_rpm.setValue(150); self.spin_q0.setValue(110); self.spin_hn.setValue(60)
            self.spin_eta_h.setValue(0.91); self.spin_eta_v.setValue(0.97); self.spin_eta_o.setValue(0.98)
            self.spin_sigma.setValue(1.40)
            self.spin_thickness.setValue(0.105)
            self.combo_naca.setCurrentText('Reversible Hydrofoil (Pump-Turbine)')

        self._refresh_scroll_areas()

    def _refresh_scroll_areas(self):
        """Makes the scrollable parameter panels re-measure their content
        after groups are shown / hidden (Kaplan and Deriaz have a different
        number of rows and edge groups). Without this the scroll range could
        stay at the previous, shorter content height and the last rows would
        be clipped behind the Compute button. The content is pinned to its
        real minimum height, and the update is repeated once the event loop
        has processed the visibility changes."""
        def refresh():
            for name in ('_general_container', '_hydro_container'):
                container = getattr(self, name, None)
                if container is None:
                    continue
                lay = container.layout()
                lay.invalidate()
                lay.activate()
                container.setMinimumHeight(lay.minimumSize().height())
                container.updateGeometry()
        refresh()
        QTimer.singleShot(0, refresh)

    def on_profile_type_change(self):
        self.group_custom.setVisible(self.combo_naca.currentText() == 'Customized (4-Digit NACA Series)')
        self._refresh_scroll_areas()

    def _build_edge_group(self, title, check_text, check_tip, hub_label, tip_label,
                          d_hub, d_tip, rng, decimals, step, hub_tip, tip_tip, law_tip):
        """Builds one swept-edge group box (check box, hub / tip offsets,
        spanwise law and live preview line). All four swept-edge groups
        (Kaplan / Deriaz, leading / trailing) share this exact layout."""
        box = QGroupBox(title)
        grid = QGridLayout(box)
        chk = QCheckBox(check_text)
        chk.setToolTip(check_tip)
        grid.addWidget(chk, 0, 0, 1, 2)
        sp_hub = make_double_spin(d_hub, -rng, rng, decimals=decimals, step=step)
        sp_tip = make_double_spin(d_tip, -rng, rng, decimals=decimals, step=step)
        add_row(grid, 1, hub_label, sp_hub, tooltip=hub_tip)
        add_row(grid, 2, tip_label, sp_tip, tooltip=tip_tip)
        combo = QComboBox()
        combo.addItems(list(TE_SPAN_LAWS))
        add_row(grid, 3, 'Spanwise Law:', combo, tooltip=law_tip)
        preview = QLabel()
        preview.setWordWrap(True)
        grid.addWidget(preview, 4, 0, 1, 2)
        chk.toggled.connect(self._update_te_panel)
        sp_hub.valueChanged.connect(self._update_te_panel)
        sp_tip.valueChanged.connect(self._update_te_panel)
        combo.currentIndexChanged.connect(self._update_te_panel)
        return box, chk, sp_hub, sp_tip, combo, preview

    def _edge_widgets(self):
        """(check, hub spin, tip spin, law combo, preview) of the four
        swept-edge groups, keyed by turbine and edge."""
        return {
            'd_te': (self.chk_te, self.spin_te_dhub, self.spin_te_dtip, self.combo_te_law, self.lbl_te_preview),
            'd_le': (self.chk_le, self.spin_le_dhub, self.spin_le_dtip, self.combo_le_law, self.lbl_le_preview),
            'k_te': (self.chk_kte, self.spin_kte_dhub, self.spin_kte_dtip, self.combo_kte_law, self.lbl_kte_preview),
            'k_le': (self.chk_kle, self.spin_kle_dhub, self.spin_kle_dtip, self.combo_kle_law, self.lbl_kle_preview),
        }

    def _set_edge_groups_visible(self, is_kaplan):
        self.group_te.setVisible(not is_kaplan)
        self.group_le.setVisible(not is_kaplan)
        self.group_kte.setVisible(is_kaplan)
        self.group_kle.setVisible(is_kaplan)

    def _update_te_panel(self, *_):
        """Enables/disables the swept-edge inputs with their check boxes and
        shows a live preview of the resulting hub and tip edge positions,
        flagging them in red if the blade would become invalid on any
        streamline (same checks as the solver, evaluated on 101 span
        stations so that two different spanwise laws are handled exactly)."""
        if not hasattr(self, 'chk_kle'):
            return
        ew = self._edge_widgets()
        for chk, hub, tip, law, _ in ew.values():
            for w in (hub, tip, law):
                w.setEnabled(chk.isChecked())
        s = np.linspace(0.0, 1.0, 101)

        def edge_line(key, nominal, sign):
            chk, hub, tip, law, _ = ew[key]
            if not chk.isChecked():
                return np.full_like(s, nominal)
            return nominal + sign * (hub.value() + (tip.value() - hub.value())
                                     * te_span_weight(law.currentText(), s))

        ok_style = "color: #2E8B57;"
        bad_style = "color: #D9534F; font-weight: bold;"
        off_style = "color: #8A8F99; font-style: italic;"

        # Deriaz: gamma lines (offsets add to gamma, positive downstream)
        g1, g2 = self.spin_gamma1.value(), self.spin_gamma2.value()
        g1v, g2v = edge_line('d_le', g1, 1.0), edge_line('d_te', g2, 1.0)
        d_ok = g1v.min() >= 0.0 and g2v.max() <= 89.0 and (g2v - g1v).min() > 1.0
        d_msg = "" if d_ok else "  (need 0 <= gamma1 and gamma1 + 1 < gamma2 <= 89 deg on every streamline)"
        # Kaplan: z lines (offsets positive downstream = towards -z)
        lz = self.spin_lz.value()
        zle, zte = edge_line('k_le', 0.0, -1.0), edge_line('k_te', -lz, -1.0)
        k_ok = (zle - zte).min() >= KAPLAN_MIN_AXIAL_FRACTION * lz
        k_msg = "" if k_ok else (f"  (axial extent must stay >= {KAPLAN_MIN_AXIAL_FRACTION * lz:.3f} m "
                                 f"on every streamline)")

        texts = {
            'd_te': (f"gamma2 = {g2:.1f} deg on every streamline.", g2v, "gamma2", "deg", 1, d_ok, d_msg),
            'd_le': (f"gamma1 = {g1:.1f} deg on every streamline.", g1v, "gamma1", "deg", 1, d_ok, d_msg),
            'k_te': (f"z_TE = {-lz:.3f} m on every streamline.", zte, "z_TE", "m", 3, k_ok, k_msg),
            'k_le': (f"z_LE = 0.000 m on every streamline.", zle, "z_LE", "m", 3, k_ok, k_msg),
        }
        for key, (off_text, line, name, unit, dec, ok, msg) in texts.items():
            chk, _, _, _, lbl = ew[key]
            if not chk.isChecked():
                lbl.setStyleSheet(off_style)
                lbl.setText("Disabled: " + off_text)
                continue
            lbl.setStyleSheet(ok_style if ok else bad_style)
            lbl.setText(f"{name}: hub {line[0]:.{dec}f} {unit} → tip {line[-1]:.{dec}f} {unit}" + msg)

    # -------------------------------------------------------------------
    # MAIN COMPUTATION
    # -------------------------------------------------------------------
    def compute_turbine(self):
        """Top-level orchestration for the COMPUTE button (both tabs). Reads
        every input widget, calls the appropriate hydrodynamic backbone
        function (compute_kaplan_backbone or compute_deriaz_backbone),
        thickens it into a solid via build_solid_blade(), stores the
        results on self for later export/rendering, fills the results
        table, and triggers the 3D render. Any physical infeasibility
        detected by the backbone functions is surfaced as a QMessageBox
        rather than silently producing invalid geometry."""
        self._set_status("Computing turbine geometry...", kind='busy')
        QApplication.processEvents()

        RPM = self.spin_rpm.value(); Q0 = self.spin_q0.value(); Hn = self.spin_hn.value()
        g = self.spin_g.value()
        eta_h = self.spin_eta_h.value(); eta_v = self.spin_eta_v.value(); eta_o = self.spin_eta_o.value()
        sigma_target = self.spin_sigma.value()
        interp_type = self.combo_interp.currentText()
        rot_sign = 1.0 if 'Counter-Clockwise' in self.combo_rot.currentText() else -1.0

        N_radios = self.spin_nradios.value()
        N_cuerda = self.spin_ncuerda.value()

        is_kaplan = (self.combo_type.currentText() == 'Kaplan (Axial)')

        if is_kaplan:
            res = compute_kaplan_backbone(
                RPM, Q0, Hn, g, eta_h, eta_v, eta_o, sigma_target, interp_type, rot_sign,
                N_radios, N_cuerda, self.spin_rhub.value(), self.spin_rtip.value(), self.spin_lz.value(),
                le_shaping=self.chk_kle.isChecked(),
                dz_le_hub=self.spin_kle_dhub.value(), dz_le_tip=self.spin_kle_dtip.value(),
                le_law=self.combo_kle_law.currentText(),
                te_shaping=self.chk_kte.isChecked(),
                dz_te_hub=self.spin_kte_dhub.value(), dz_te_tip=self.spin_kte_dtip.value(),
                te_law=self.combo_kte_law.currentText())
        else:
            res = compute_deriaz_backbone(
                RPM, Q0, Hn, g, eta_h, eta_v, eta_o, sigma_target, interp_type, rot_sign,
                N_radios, N_cuerda, self.spin_re_int.value(), self.spin_re_ext.value(),
                self.spin_gamma1.value(), self.spin_gamma2.value(),
                te_shaping=self.chk_te.isChecked(),
                d_gamma2_hub=self.spin_te_dhub.value(),
                d_gamma2_tip=self.spin_te_dtip.value(),
                te_law=self.combo_te_law.currentText(),
                le_shaping=self.chk_le.isChecked(),
                d_gamma1_hub=self.spin_le_dhub.value(),
                d_gamma1_tip=self.spin_le_dtip.value(),
                le_law=self.combo_le_law.currentText())

        if res['error'] is not None:
            title = 'Physical Limit Error' if 'instability' in res['error'] else 'Geometric Error'
            self._set_status(f"Error: {res['error']}", kind='error')
            QMessageBox.critical(self, title, res['error'])
            return

        # --- Hydrofoil profile and solid blade generation ---
        profile_type = self.combo_naca.currentText()
        t_rel_input = self.spin_thickness.value()
        hub_to_tip_ratio = self.spin_hub_to_tip.value()
        m_hub, p_hub = self.spin_m_hub.value(), self.spin_p_hub.value()
        m_tip, p_tip = self.spin_m_tip.value(), self.spin_p_tip.value()

        X_mid, Y_mid, Z_mid = res['X_mid'], res['Y_mid'], res['Z_mid']
        X_ext, Y_ext, Z_ext, X_int, Y_int, Z_int = build_solid_blade(
            X_mid, Y_mid, Z_mid, profile_type, t_rel_input, N_cuerda, N_radios,
            hub_to_tip_ratio, m_hub, p_hub, m_tip, p_tip,
            streamsurface='cylinder' if is_kaplan else 'sphere',
            # Thickness referred to the unswept hub chord (Kaplan keeps its
            # original reference, the actual hub chord, when nothing is swept)
            t_ref_chord=(res['c_hub_nominal']
                         if (not is_kaplan or res['le_shaping'] or res['te_shaping']) else None))

        # --- Save results on the instance ---
        self.X_mid, self.Y_mid, self.Z_mid = X_mid, Y_mid, Z_mid
        self.X_sol_ext, self.Y_sol_ext, self.Z_sol_ext = X_ext, Y_ext, Z_ext
        self.X_sol_int, self.Y_sol_int, self.Z_sol_int = X_int, Y_int, Z_int
        self.radius_vec = res['radius_vec']
        self.beta1_deg, self.beta2_deg = res['b1_vec'], res['b2_vec']
        self.Z_optimo_current = res['Z_optimo']
        self.R_color = res['R_color']
        self.last_is_kaplan = is_kaplan
        self.last_backbone = res
        self.is_computed = True
        self.btn_export_cad.setEnabled(True)
        self.btn_export_excel.setEnabled(True)

        # -----------------------------------------------------------------
        # DIRECT HYDRAULIC CALCULATIONS FOR THE RESULTS TABLE
        # -----------------------------------------------------------------
        rho = self.spin_rho.value()  # water density (kg/m3)
        eta_t = eta_h * eta_v * eta_o
        omega = (2.0 * np.pi * RPM) / 60.0

        # Shaft power and torque
        P_hyd = rho * g * Q0 * Hn
        P_mech = P_hyd * eta_t
        Torque = P_mech / omega if omega > 0 else 0.0

        # -----------------------------------------------------------------
        # BUILD RESULTS TABLE
        # -----------------------------------------------------------------
        SEC = '__section__'
        ch, W1, W2 = res['chord_vec'], res['W1_vec'], res['W2_vec']
        if is_kaplan:
            zle, zte = res['z_le_vec'], res['z_te_vec']
            edge_rows = [
                ('Leading Edge z (hub / tip)', f"{zle[0]:.3f} / {zle[-1]:.3f} m"),
                ('Trailing Edge z (hub / tip)', f"{zte[0]:.3f} / {zte[-1]:.3f} m"),
            ]
        else:
            g1v, g2v = np.degrees(res['gamma1_vec']), np.degrees(res['gamma2_vec'])
            edge_rows = [
                ('Inlet Angle gamma1 (hub / tip)', f"{g1v[0]:.1f} / {g1v[-1]:.1f} deg"),
                ('Outlet Angle gamma2 (hub / tip)', f"{g2v[0]:.1f} / {g2v[-1]:.1f} deg"),
            ]
        # Hub / tip diagnostics shown for every design, so a swept edge can
        # be compared against the unswept one: W1 / W2 (relative velocities
        # at the edges) are the leading- / trailing-edge cavitation
        # indicators (required NPSH grows with W^2/2g); the chord Reynolds
        # number confirms the flow regime.
        rows = [
            (SEC, 'Performance'),
            ('Total Efficiency (eta_t)', f"{eta_t * 100:.2f} %"),
            ('Gross Hydraulic Power (P_hyd)', f"{P_hyd / 1e3:.2f} kW"),
            ('Net Mechanical Power (P_mech)', f"{P_mech / 1e3:.2f} kW"),
            ('Shaft Torque (T)', f"{Torque / 1e3:.2f} kN.m"),
            ('Angular Speed (omega)', f"{omega:.2f} rad/s"),
            ('Specific Speed (nq)', f"{res['nq']:.2f}"),
            (SEC, 'Runner Geometry'),
            ('Airfoil Selection', profile_type),
            ('Number of Blades (Z)', f"{res['Z_optimo']}"),
            (res['rm_label'], res['rm_val']),
            ('Integrated 3D Chord (L_chord_ref)', f"{res['L_chord_reference']:.3f} m"),
        ] + edge_rows + [
            ('Blade Chord (hub / tip)', f"{ch[0]:.3f} / {ch[-1]:.3f} m"),
            (SEC, 'Flow Checks (Cavitation / Regime)'),
            ('Inlet Rel. Velocity W1 (hub / tip)', f"{W1[0]:.2f} / {W1[-1]:.2f} m/s"),
            ('Outlet Rel. Velocity W2 (hub / tip)', f"{W2[0]:.2f} / {W2[-1]:.2f} m/s"),
            ('Chord Reynolds W2.c/nu (hub / tip)',
             f"{W2[0] * ch[0] / NU_WATER_20C:.2e} / {W2[-1] * ch[-1] / NU_WATER_20C:.2e}"),
        ]
        self._results_rows = rows
        self._fill_results_table()

        # Render in 3D
        try:
            self._render(res, is_kaplan)
        except Exception as e:
            self._set_status(f"3D render error: {e}", kind='error')
            QMessageBox.critical(
                self, "3D Render Error",
                f"The hydraulic/geometric computation succeeded (see results table below), "
                f"but the 3D viewer failed to render:\n\n{e}\n\n"
                f"This is usually a PyVista/VTK version incompatibility, not a problem "
                f"with your design parameters.")
            return

        self._set_status(
            f"Computation complete: {res['Z_optimo']} blades, {profile_type}.", kind='ok')
        self.last_computed_label.setText(
            f"Last computed: {datetime.datetime.now().strftime('%H:%M:%S')}")

    # -------------------------------------------------------------------
    # 3D RENDER (full resolution via PyVista; export uses the same mesh)
    # -------------------------------------------------------------------
    def _render(self, res, is_kaplan):
        Z_optimo = res['Z_optimo']
        delta_angle = (2 * np.pi) / Z_optimo
        metal_color = '#666666'

        # Preserve the user's current camera view (angle + zoom) across
        # recomputes; only fall back to the canonical default view the very
        # first time anything gets rendered, OR whenever the turbine type
        # itself changed since the last render (Kaplan <-> Deriaz have very
        # different geometry scale/position, so reusing the old camera would
        # leave the new geometry off-center or out of view).
        preserve_camera = (
            getattr(self, '_has_rendered_once', False)
            and getattr(self, '_last_rendered_is_kaplan', None) == is_kaplan
        )
        if preserve_camera:
            saved_cam_mid = self.plotter_mid.camera_position
            saved_cam_solid = self.plotter_solid.camera_position

        # -----------------------------------------------------------------
        # 0. COLOR LIMITS AND HUB GEOMETRY
        # -----------------------------------------------------------------
        if is_kaplan:
            R_cubo = res.get('R_hub', res.get('hub_radius', 0.3))
            L_z = res.get('L_z', 0.35)
            z_le = res.get('z_le_vec', np.array([0.0]))
            z_te = res.get('z_te_vec', np.array([-L_z]))

            def axial_band(radius, z_top, z_bot, **kw):
                return pv.Cylinder(center=(0, 0, 0.5 * (z_top + z_bot)), direction=(0, 0, 1),
                                   radius=radius, height=z_top - z_bot, **kw)

            # Each wall spans exactly the blade edge that lies on it: the hub
            # from the hub leading edge to the hub trailing edge, and the
            # outer casing (discharge ring) between the tip edges (both equal
            # to z = 0 .. -L_z unless the swept edges are enabled). The casing
            # is an open-ended tube so the semi-transparent wall does not hide
            # the runner from above, drawn with a small visual tip clearance
            # (CASING_CLEARANCE) so it never coincides with the blade tip
            # faces (avoids z-fighting).
            hub_mesh = axial_band(R_cubo, z_le[0], z_te[0], resolution=60)
            casing_mesh = axial_band(res.get('tip_radius', 0.65) * (1.0 + CASING_CLEARANCE),
                                     z_le[-1], z_te[-1], resolution=90, capping=False)
            # Kaplan color range
            r_min = np.min(res['R_color'])
            r_max = np.max(res['R_color'])
        else:
            Re_int = res.get('Re_int', 2.0)
            Re_ext = res.get('Re_ext', 2.6)
            gamma1 = res.get('gamma1', np.radians(30.0))
            gamma2 = res.get('gamma2', np.radians(60.0))
            gamma2_vec = res.get('gamma2_vec', np.array([gamma2]))
            gamma1_vec = res.get('gamma1_vec', np.array([gamma1]))

            def spherical_band(Re, g_start, g_end):
                gg_mesh, tg_mesh = np.meshgrid(
                    np.linspace(g_start, g_end, 30),
                    np.linspace(0, 2 * np.pi, 61)
                )
                return pv.StructuredGrid(Re * np.cos(gg_mesh) * np.cos(tg_mesh),
                                         Re * np.cos(gg_mesh) * np.sin(tg_mesh),
                                         -Re * np.sin(gg_mesh))

            # Each wall spans exactly the blade edge that lies on it: the hub
            # sphere (Re_int) from the hub inlet to the hub outlet angle, and
            # the outer casing sphere (Re_ext) between the tip inlet and
            # outlet angles. With swept edges these differ; otherwise both
            # span gamma1 .. gamma2.
            hub_mesh = spherical_band(Re_int, gamma1_vec[0], gamma2_vec[0])
            casing_mesh = spherical_band(Re_ext * (1.0 + CASING_CLEARANCE), gamma1_vec[-1], gamma2_vec[-1])

            # Color range = actual projected cylindrical radius of the blade
            # (identical to Re_int*cos(gamma2) .. Re_ext*cos(gamma1) for an
            # unswept trailing edge, and still exact when gamma2 varies).
            r_min = np.min(res['R_color'])
            r_max = np.max(res['R_color'])

        # -----------------------------------------------------------------
        # 1. RENDER A: MEAN SURFACE (concentric 2D grid)
        # -----------------------------------------------------------------
        self.plotter_mid.clear()
        self.plotter_mid.set_background(self._plot_bg_color())

        self.plotter_mid.enable_depth_peeling()

        self.plotter_mid.add_text(f"Mean Surface Design ({Z_optimo} Blades)", position='upper_left', font_size=10, color=self._plot_text_color())

        self.plotter_mid.add_mesh(hub_mesh, color=metal_color, opacity=0.85, smooth_shading=True, ambient=0.45, diffuse=0.65, specular=0.05)
        if casing_mesh is not None:
            self.plotter_mid.add_mesh(casing_mesh, color=metal_color, opacity=0.15, smooth_shading=True, ambient=0.45, diffuse=0.65, specular=0.05)

        # Compute continuous projected cylindrical radius matrix
        R_matrix = np.sqrt(self.X_mid**2 + self.Y_mid**2)

        for k in range(Z_optimo):
            ang = k * delta_angle
            Xr = self.X_mid * np.cos(ang) - self.Y_mid * np.sin(ang)
            Yr = self.X_mid * np.sin(ang) + self.Y_mid * np.cos(ang)

            grid_mid = pv.StructuredGrid(Xr, Yr, self.Z_mid)

            # Correct index mapping to avoid streaks or seams
            if grid_mid.dimensions[0] == R_matrix.shape[0]:
                grid_mid['Radius'] = R_matrix.ravel(order='F')
            else:
                grid_mid['Radius'] = R_matrix.T.ravel(order='F')

            self.plotter_mid.add_mesh(
                grid_mid,
                scalars='Radius',
                cmap='viridis',
                clim=[r_min, r_max],
                smooth_shading=True,
                ambient=0.45,
                diffuse=0.65,
                specular=0.05,
                show_scalar_bar=False
            )

        # Same soft three-point lighting as the solid view, so the hub and
        # casing look identical in both viewports
        self._apply_soft_lighting(self.plotter_mid)

        self.plotter_mid.add_scalar_bar(title="Radius (m)", color=self._plot_text_color(),
                                         position_x=0.22, width=0.52)
        if preserve_camera:
            self.plotter_mid.camera_position = saved_cam_mid
        else:
            self._set_default_camera_view(self.plotter_mid)
        self.plotter_mid.render()

        # -----------------------------------------------------------------
        # 2. RENDER B: SOLID BLADE (smooth normals to avoid faceted edges)
        # -----------------------------------------------------------------
        self.plotter_solid.clear()
        self.plotter_solid.set_background(self._plot_bg_color())

        naca_text = self.combo_naca.currentText() if hasattr(self, 'combo_naca') else "NACA"
        self.plotter_solid.add_text(f"Solid Runner ({naca_text})", position='upper_left', font_size=10, color=self._plot_text_color())

        self.plotter_solid.enable_depth_peeling()
        self.plotter_solid.add_mesh(hub_mesh, color=metal_color, opacity=0.85, smooth_shading=True, ambient=0.45, diffuse=0.65, specular=0.05)
        if casing_mesh is not None:
            self.plotter_solid.add_mesh(casing_mesh, color=metal_color, opacity=0.15, smooth_shading=True, ambient=0.45, diffuse=0.65, specular=0.05)

        # Rebuild the 3D solid with end caps
        F, V = build_export_mesh(
            self.X_sol_ext, self.Y_sol_ext, self.Z_sol_ext,
            self.X_sol_int, self.Y_sol_int, self.Z_sol_int,
            self.X_mid, self.Y_mid, self.Z_mid, is_solid=True
        )

        if len(F) > 0 and len(V) > 0:
            num_faces = F.shape[0]
            padding = np.full((num_faces, 1), 3, dtype=np.int32)
            faces_vtk = np.hstack((padding, F)).astype(np.int32).ravel()

            blade_base = pv.PolyData(V, faces_vtk)

            # SMOOTH NORMALS: removes dark facet lines and edge discontinuities
            blade_base = blade_base.compute_normals(
                cell_normals=False,
                point_normals=True,
                feature_angle=60.0,
                split_vertices=True
            )

            # Color gradient by projected radius
            R_verts = np.sqrt(blade_base.points[:, 0]**2 + blade_base.points[:, 1]**2)
            blade_base['Radius'] = R_verts

            for k in range(Z_optimo):
                angle_deg = np.degrees(k * delta_angle)
                blade_rotated = blade_base.rotate_z(angle_deg, inplace=False)

                self.plotter_solid.add_mesh(
                    blade_rotated,
                    scalars='Radius',
                    cmap='viridis',
                    clim=[r_min, r_max],
                    smooth_shading=True,
                    ambient=0.45,
                    diffuse=0.65,
                    specular=0.05,
                    show_edges=False,
                    show_scalar_bar=False
                )

        # Soft three-point lighting setup (same as the mean-surface view)
        self._apply_soft_lighting(self.plotter_solid)

        self.plotter_solid.add_scalar_bar(title="Radius (m)", color=self._plot_text_color(),
                                         position_x=0.22, width=0.52)
        if preserve_camera:
            self.plotter_solid.camera_position = saved_cam_solid
        else:
            self._set_default_camera_view(self.plotter_solid)
        self.plotter_solid.render()

        self._has_rendered_once = True
        self._last_rendered_is_kaplan = is_kaplan

    @staticmethod
    def _apply_soft_lighting(plotter):
        """Soft three-point lighting shared by both 3D viewports."""
        plotter.remove_all_lights()
        plotter.add_light(pv.Light(position=(0, 0, 10), focal_point=(0, 0, 0), color=[0.6, 0.6, 0.6]))
        plotter.add_light(pv.Light(position=(0, 0, -10), focal_point=(0, 0, 0), color=[0.4, 0.4, 0.4]))
        plotter.add_light(pv.Light(position=(5, -5, 2), focal_point=(0, 0, 0), color=[0.5, 0.5, 0.5]))

    def _set_default_camera_view(self, plotter):
        """Sets the canonical default camera orientation (isometric, Z-up,
        no roll) and fits the view to the current geometry bounds."""
        plotter.view_isometric()
        plotter.reset_camera()

    def reset_3d_view(self):
        """Restores both 3D viewports to the default camera angle (not just
        re-centering/zooming, but also resetting the viewing orientation)."""
        if hasattr(self, 'plotter_mid'):
            self._set_default_camera_view(self.plotter_mid)
            self._set_default_camera_view(self.plotter_solid)
        self._set_status("3D view reset to default camera position.")

    # -------------------------------------------------------------------
    # CAD EXPORT (STL mesh / STEP + IGES exact B-spline geometry)
    # -------------------------------------------------------------------
    def export_cad(self):
        if not self.is_computed:
            QMessageBox.warning(self, "Attention", "Compute geometry first.")
            return

        is_solid = (self.combo_export_type.currentText() == 'Solid Blade (Full)')
        fmt_text = self.combo_export_format.currentText()
        if 'STEP' in fmt_text:
            fmt, default_name, filter_str = 'step', 'TurbineBlade_Export.step', 'STEP Files (*.step *.stp)'
        elif 'IGES' in fmt_text:
            fmt, default_name, filter_str = 'iges', 'TurbineBlade_Export.igs', 'IGES Files (*.igs *.iges)'
        else:
            fmt, default_name, filter_str = 'stl', 'TurbineBlade_Export.stl', 'STL Files (*.stl)'

        file_path, _ = QFileDialog.getSaveFileName(self, "Save CAD Geometry", default_name, filter_str)
        if not file_path:
            return

        self._set_status(f"Exporting {fmt.upper()} geometry...", kind='busy')
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            if fmt == 'stl':
                F, V = build_export_mesh(
                    self.X_sol_ext, self.Y_sol_ext, self.Z_sol_ext,
                    self.X_sol_int, self.Y_sol_int, self.Z_sol_int,
                    self.X_mid, self.Y_mid, self.Z_mid, is_solid)
                write_stl_ascii(file_path, F, V)
                detail = "Triangulated mesh (coordinates in metres)."
            else:
                patches = build_cad_patches(
                    self.X_sol_ext, self.Y_sol_ext, self.Z_sol_ext,
                    self.X_sol_int, self.Y_sol_int, self.Z_sol_int,
                    self.X_mid, self.Y_mid, self.Z_mid, is_solid)
                if fmt == 'step':
                    detail = export_step(file_path, patches, is_solid)
                else:
                    write_iges_nurbs(file_path, patches)
                    detail = f"{len(patches)} exact B-spline surface(s), IGES entity 128."
                detail += "\nUnits: millimetres."
        except Exception as e:
            QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, "Export Failed", f"\u2717 Export Error: {e}")
            self._set_status(f"Export failed: {e}", kind='error')
            return
        QApplication.restoreOverrideCursor()

        QMessageBox.information(self, "Export Success",
                                 f"\u2713 Geometry exported successfully to:\n{file_path}\n\n{detail}")
        self._set_status(f"CAD geometry exported to: {file_path}", kind='ok')

    # -------------------------------------------------------------------
    # EXCEL EXPORT (blade angles)
    # -------------------------------------------------------------------
    def export_excel(self):
        if not self.is_computed:
            QMessageBox.warning(self, "Attention", "Compute geometry first.")
            return

        file_path, _ = QFileDialog.getSaveFileName(
            self, "Save Excel Report", "Blade_Angles_Data.xlsx", "Excel Files (*.xlsx)")
        if not file_path:
            return

        try:
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = "Blade Angles"
            if self.last_is_kaplan:
                # Kaplan: also the axial position of the leading and trailing
                # edge of each streamline (constant unless swept).
                zle, zte = self.last_backbone['z_le_vec'], self.last_backbone['z_te_vec']
                ws.append(['Radius_m', 'InletAngle_Beta1_deg', 'OutletAngle_Beta2_deg',
                           'LeadingEdge_z_m', 'TrailingEdge_z_m'])
                for r_val, b1, b2, z1, z2 in zip(self.radius_vec, self.beta1_deg, self.beta2_deg, zle, zte):
                    ws.append([float(r_val), float(b1), float(b2), float(z1), float(z2)])
            else:
                # Deriaz: also the outlet / inlet cone angles of each
                # streamline (constant unless the swept edges are enabled).
                g2_deg = np.degrees(self.last_backbone['gamma2_vec'])
                g1_deg = np.degrees(self.last_backbone['gamma1_vec'])
                ws.append(['Radius_m', 'InletAngle_Beta1_deg', 'OutletAngle_Beta2_deg',
                           'OutletConeAngle_Gamma2_deg', 'InletConeAngle_Gamma1_deg'])
                for r_val, b1, b2, g2, g1 in zip(self.radius_vec, self.beta1_deg, self.beta2_deg,
                                                 g2_deg, g1_deg):
                    ws.append([float(r_val), float(b1), float(b2), float(g2), float(g1)])
            wb.save(file_path)

            QMessageBox.information(self, "Export Success", f"\u2713 Excel report saved to:\n{file_path}")
            self._set_status(f"Excel report saved to: {file_path}", kind='ok')
        except Exception as e:
            QMessageBox.critical(self, "Export Failed", f"\u2717 Excel Export Error: {e}")
            self._set_status(f"Excel export failed: {e}", kind='error')

    # =====================================================================
    # PROFESSIONAL EDITION - ADDITIONAL UTILITIES
    # (Save/Load Configuration, Reset, Copy Table, About)
    # =====================================================================

    def gather_configuration(self):
        """Collects all design parameters into a JSON-serializable dict."""
        return {
            'TurbineType': self.combo_type.currentText(),
            'RPM': self.spin_rpm.value(),
            'RotationDirection': self.combo_rot.currentText(),
            'Q0': self.spin_q0.value(),
            'Hn': self.spin_hn.value(),
            'g': self.spin_g.value(),
            'rho': self.spin_rho.value(),
            'EtaH': self.spin_eta_h.value(),
            'EtaV': self.spin_eta_v.value(),
            'EtaO': self.spin_eta_o.value(),
            'Sigma': self.spin_sigma.value(),
            'InterpolationScheme': self.combo_interp.currentText(),
            'R_hub': self.spin_rhub.value(),
            'R_tip': self.spin_rtip.value(),
            'L_z': self.spin_lz.value(),
            'Re_int': self.spin_re_int.value(),
            'Re_ext': self.spin_re_ext.value(),
            'gamma1_deg': self.spin_gamma1.value(),
            'gamma2_deg': self.spin_gamma2.value(),
            'SweptTrailingEdge': self.chk_te.isChecked(),
            'TE_dGamma2_hub_deg': self.spin_te_dhub.value(),
            'TE_dGamma2_tip_deg': self.spin_te_dtip.value(),
            'TE_SpanwiseLaw': self.combo_te_law.currentText(),
            'SweptLeadingEdge': self.chk_le.isChecked(),
            'LE_dGamma1_hub_deg': self.spin_le_dhub.value(),
            'LE_dGamma1_tip_deg': self.spin_le_dtip.value(),
            'LE_SpanwiseLaw': self.combo_le_law.currentText(),
            'Kaplan_SweptTrailingEdge': self.chk_kte.isChecked(),
            'Kaplan_TE_dz_hub_m': self.spin_kte_dhub.value(),
            'Kaplan_TE_dz_tip_m': self.spin_kte_dtip.value(),
            'Kaplan_TE_SpanwiseLaw': self.combo_kte_law.currentText(),
            'Kaplan_SweptLeadingEdge': self.chk_kle.isChecked(),
            'Kaplan_LE_dz_hub_m': self.spin_kle_dhub.value(),
            'Kaplan_LE_dz_tip_m': self.spin_kle_dtip.value(),
            'Kaplan_LE_SpanwiseLaw': self.combo_kle_law.currentText(),
            'HydrofoilProfile': self.combo_naca.currentText(),
            'MaxRelThickness': self.spin_thickness.value(),
            'HubToTipRatio': self.spin_hub_to_tip.value(),
            'm_hub': self.spin_m_hub.value(),
            'p_hub': self.spin_p_hub.value(),
            'm_tip': self.spin_m_tip.value(),
            'p_tip': self.spin_p_tip.value(),
            'N_radii': self.spin_nradios.value(),
            'N_chord': self.spin_ncuerda.value(),
            'ExportGeometry': self.combo_export_type.currentText(),
            'CADFormat': self.combo_export_format.currentText(),
        }

    def save_configuration(self):
        file_path, _ = QFileDialog.getSaveFileName(
            self, "Save Design Configuration", "TurbineDesign_Config.json", "JSON Files (*.json)")
        if not file_path:
            return
        try:
            cfg = self.gather_configuration()
            with open(file_path, 'w', encoding='utf-8') as f:
                json.dump(cfg, f, indent=2)
            self._set_status(f"Configuration saved to: {file_path}", kind='ok')
        except Exception as e:
            QMessageBox.critical(self, "Save Failed", f"\u2717 Could not save configuration: {e}")
            self._set_status(f"Save failed: {e}", kind='error')

    def load_configuration(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Load Design Configuration", "", "JSON Files (*.json)")
        if not file_path:
            return
        try:
            with open(file_path, 'r', encoding='utf-8') as f:
                cfg = json.load(f)

            self.combo_type.setCurrentText(cfg['TurbineType'])
            self.spin_rpm.setValue(cfg['RPM'])
            self.combo_rot.setCurrentText(cfg['RotationDirection'])
            self.spin_q0.setValue(cfg['Q0'])
            self.spin_hn.setValue(cfg['Hn'])
            self.spin_g.setValue(cfg['g'])
            self.spin_rho.setValue(cfg['rho'])
            self.spin_eta_h.setValue(cfg['EtaH'])
            self.spin_eta_v.setValue(cfg['EtaV'])
            self.spin_eta_o.setValue(cfg['EtaO'])
            self.spin_sigma.setValue(cfg['Sigma'])
            self.combo_interp.setCurrentText(cfg['InterpolationScheme'])
            self.spin_rhub.setValue(cfg['R_hub'])
            self.spin_rtip.setValue(cfg['R_tip'])
            self.spin_lz.setValue(cfg['L_z'])
            self.spin_re_int.setValue(cfg['Re_int'])
            self.spin_re_ext.setValue(cfg['Re_ext'])
            self.spin_gamma1.setValue(cfg['gamma1_deg'])
            self.spin_gamma2.setValue(cfg['gamma2_deg'])
            # Swept edges: optional keys, so configuration files saved before
            # these features existed still load (features off).
            self.chk_te.setChecked(bool(cfg.get('SweptTrailingEdge', False)))
            self.spin_te_dhub.setValue(cfg.get('TE_dGamma2_hub_deg', 0.0))
            self.spin_te_dtip.setValue(cfg.get('TE_dGamma2_tip_deg', -8.0))
            self.combo_te_law.setCurrentText(cfg.get('TE_SpanwiseLaw', 'Linear'))
            self.chk_le.setChecked(bool(cfg.get('SweptLeadingEdge', False)))
            self.spin_le_dhub.setValue(cfg.get('LE_dGamma1_hub_deg', 0.0))
            self.spin_le_dtip.setValue(cfg.get('LE_dGamma1_tip_deg', 0.0))
            self.combo_le_law.setCurrentText(cfg.get('LE_SpanwiseLaw', 'Linear'))
            self.chk_kte.setChecked(bool(cfg.get('Kaplan_SweptTrailingEdge', False)))
            self.spin_kte_dhub.setValue(cfg.get('Kaplan_TE_dz_hub_m', 0.0))
            self.spin_kte_dtip.setValue(cfg.get('Kaplan_TE_dz_tip_m', 0.0))
            self.combo_kte_law.setCurrentText(cfg.get('Kaplan_TE_SpanwiseLaw', 'Linear'))
            self.chk_kle.setChecked(bool(cfg.get('Kaplan_SweptLeadingEdge', False)))
            self.spin_kle_dhub.setValue(cfg.get('Kaplan_LE_dz_hub_m', 0.0))
            self.spin_kle_dtip.setValue(cfg.get('Kaplan_LE_dz_tip_m', 0.0))
            self.combo_kle_law.setCurrentText(cfg.get('Kaplan_LE_SpanwiseLaw', 'Linear'))
            self.combo_naca.setCurrentText(cfg['HydrofoilProfile'])
            self.spin_thickness.setValue(cfg['MaxRelThickness'])
            self.spin_hub_to_tip.setValue(cfg['HubToTipRatio'])
            self.spin_m_hub.setValue(cfg['m_hub'])
            self.spin_p_hub.setValue(cfg['p_hub'])
            self.spin_m_tip.setValue(cfg['m_tip'])
            self.spin_p_tip.setValue(cfg['p_tip'])
            self.spin_nradios.setValue(cfg['N_radii'])
            self.spin_ncuerda.setValue(cfg['N_chord'])
            self.combo_export_type.setCurrentText(cfg['ExportGeometry'])
            self.combo_export_format.setCurrentText(cfg['CADFormat'])

            # Refresh panel visibility (Kaplan/Deriaz, Customized) without
            # overwriting the values that were just loaded with factory defaults.
            is_kaplan = (self.combo_type.currentText() == 'Kaplan (Axial)')
            self.group_kaplan.setVisible(is_kaplan)
            self.group_deriaz.setVisible(not is_kaplan)
            self._set_edge_groups_visible(is_kaplan)
            self.on_profile_type_change()
            self._refresh_scroll_areas()
            self._update_te_panel()

            self._set_status(
                f"Configuration loaded from: {file_path} - press COMPUTE to regenerate.", kind='info')
        except Exception as e:
            QMessageBox.critical(self, "Load Failed", f"\u2717 Could not load configuration: {e}")
            self._set_status(f"Load failed: {e}", kind='error')

    def reset_to_defaults(self):
        """Restores every field, and the app state, to the pristine
        Kaplan-default configuration (matching a fresh app start)."""
        # Force the turbine type back to Kaplan first (the canonical
        # starting default) - previously this was never touched, so
        # clicking Reset while on Deriaz only refreshed Deriaz-specific
        # fields and looked like it "did nothing".
        self.combo_type.setCurrentText('Kaplan (Axial)')
        self.combo_rot.setCurrentText('Counter-Clockwise (Standard)')
        self.spin_g.setValue(9.81)
        self.spin_rho.setValue(1000)
        self.combo_interp.setCurrentText('Cubic (Standard)')

        # Explicit call, not just relying on the signal from setCurrentText
        # above (which is a no-op if it was already on Kaplan) - resets
        # RPM/Q0/Hn/eta/sigma/thickness/NACA for Kaplan.
        self.on_turbine_type_change()

        self.spin_rhub.setValue(0.30); self.spin_rtip.setValue(0.65); self.spin_lz.setValue(0.35)
        self.spin_re_int.setValue(2.00); self.spin_re_ext.setValue(2.60)
        self.spin_gamma1.setValue(30.0); self.spin_gamma2.setValue(60.0)
        self.chk_te.setChecked(False)
        self.spin_te_dhub.setValue(0.0); self.spin_te_dtip.setValue(-8.0)
        self.combo_te_law.setCurrentText('Linear')
        for chk, hub, tip, law, _ in self._edge_widgets().values():
            if chk is self.chk_te:
                continue
            chk.setChecked(False); hub.setValue(0.0); tip.setValue(0.0); law.setCurrentText('Linear')

        self.spin_hub_to_tip.setValue(0.65)
        self.spin_m_hub.setValue(2.0); self.spin_p_hub.setValue(4.0)
        self.spin_m_tip.setValue(0.0); self.spin_p_tip.setValue(4.0)
        self.spin_nradios.setValue(100); self.spin_ncuerda.setValue(200)

        self.combo_export_type.setCurrentText('Solid Blade (Full)')
        self.combo_export_format.setCurrentText('STEP (*.step / *.stp)')

        self.on_profile_type_change()

        # Clear any previous computation results so the reset is visually
        # unambiguous, instead of silently leaving a stale 3D render/table
        # from before that no longer matches the (now reset) input fields.
        self.is_computed = False
        self._results_rows = []
        self.table.clearSpans()
        self.table.setRowCount(0)
        self.btn_export_cad.setEnabled(False)
        self.btn_export_excel.setEnabled(False)
        self._has_rendered_once = False
        self._last_rendered_is_kaplan = None
        try:
            self.plotter_mid.clear()
            self.plotter_solid.clear()
            bg_col = self._plot_bg_color()
            self.plotter_mid.set_background(bg_col)
            self.plotter_solid.set_background(bg_col)
            self.plotter_mid.render()
            self.plotter_solid.render()
        except Exception:
            pass

        self.reset_3d_view()
        self._set_status("All parameters reset to defaults. Press COMPUTE to regenerate the geometry.")
        self.last_computed_label.setText("")

    def copy_results_to_clipboard(self):
        if not self.is_computed or self.table.rowCount() == 0:
            QMessageBox.warning(self, "Attention", "Compute geometry first.")
            return
        lines = []
        for name, value in self._results_rows:
            if name == '__section__':
                lines.append(f"[{value}]")
            else:
                lines.append(f"{name}\t{value}")
        QApplication.clipboard().setText("\n".join(lines))
        self._set_status("Results table copied to clipboard.", kind='ok')

    def show_about(self):
        QMessageBox.information(self, "About KaplanDeriaz3D", (
            "<b>KaplanDeriaz3D - Hydraulic Turbine Blade Designer</b><br>"
            "Professional Edition (Python / PySide6 / PyVista)<br><br>"
            "Solid 3D blade designer for Kaplan (axial) and Deriaz (diagonal) "
            "hydraulic turbine runners, with parametric hydrofoil profiles, "
            "CAD (STL/STEP/IGES) export and Excel blade-angle reports.<br><br>"
            "The underlying hydraulic and geometric formulation (velocity "
            "triangles and beta-angle interpolation laws) is unchanged from "
            "the original computational core.<br><br>"
            "All information can be found on https://github.com/KaplanDeriaz3D."))

# =============================================================================
# ENTRY POINT
# =============================================================================
if __name__ == '__main__':
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)
    window = KaplanDeriaz3DApp()
    window.showMaximized()
    sys.exit(app.exec())
