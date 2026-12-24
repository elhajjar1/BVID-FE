"""Orthotropic composite material model + built-in material library."""

from __future__ import annotations

from dataclasses import dataclass, fields
from typing import Optional

import numpy as np

from bvidfe._validation import (
    require_finite,
    require_non_negative,
    require_positive,
    store_builtin_numbers,
)


@dataclass
class OrthotropicMaterial:
    """Orthotropic composite ply material with strengths, toughnesses, and
    impact-mapping calibration constants.

    Units: moduli and strengths in MPa (N/mm^2), fracture toughness in N/mm,
    density in kg/mm^3 (e.g. 1.58e-6 for CFRP, matching 1.58 g/cm^3).

    Through-thickness strengths (Zt, Zc) and the 1-3 shear strength (S13)
    are optional. For unidirectional CFRP plies under the transverse-isotropy
    assumption, leaving these as ``None`` falls back to the in-plane
    transverse values via the ``Zt_resolved`` / ``Zc_resolved`` /
    ``S13_resolved`` properties (Zt → Yt, Zc → Yc, S13 → S12). Override only
    when material-specific through-thickness data are available — measured
    Zt is typically 20-40% lower than Yt for void-prone CFRP (Makeev et al.
    2012, *Composites Part A*).

    Attributes
    ----------
    name : str
        Label (``MATERIAL_LIBRARY`` key for the presets).
    E11, E22 : float
        Fibre-direction and transverse Young's moduli (MPa); E33 = E22.
    nu12 : float
        Major Poisson's ratio, ``-1 < nu12 < 0.5``.
    G12, G13, G23 : float
        Shear moduli (MPa).
    Xt, Xc, Yt, Yc : float
        Fibre-direction and transverse tensile / compressive strengths
        (MPa, positive magnitudes).
    S12, S23 : float
        In-plane and transverse (2-3) shear strengths (MPa).
    G_Ic, G_IIc : float
        Mode I and mode II interlaminar fracture toughness (N/mm). G_IIc
        sets the impact onset load and the damage area; both set the
        delamination-growth toughness (Benzeggagh-Kenane) of the
        semi-analytical and fe3d CAI.
    rho : float
        Density (kg/mm^3), ``1e-7 <= rho <= 1e-5``; used for the
        impactor-to-plate mass ratio.
    olsson_alpha : float
        Fraction of the impact energy that delaminates, once the impact is
        past the onset energy: ``DPA = olsson_alpha * (E - (1 -
        olsson_onset_share) * E_onset) / G_IIc``. Default 0.0765 (fitted to
        Lovejoy & Scotti's IM7/8552 C-scan areas); 0.054 for AS4/8552,
        0.0393 for AS4/3501-6 and 0.0605 for T800S/3900-2B (with
        ``olsson_onset_share`` = 0), each fitted to measured areas on that
        material. Fitted together with ``olsson_onset_share``: change the
        two together.
    dent_beta, dent_gamma : float
        Dent depth ``d = dent_beta * (E - E_onset) ** dent_gamma`` (mm, E in
        J) for a hemispherical impactor, times an impactor-shape factor
        (8.5 conical, 0.03 flat), capped at ``h / 2`` (h the laminate
        thickness). Defaults 0.044 mm/J^0.57 and 0.57, fitted to the
        measured dents of Lovejoy & Scotti (IM7/8552) and Hasebe et al.
        (T800S/3900-2B). The dent does not enter any strength.
    dent_knee_severity, dent_fibre_coeff_mm : float
        The dent above the fibre-failure knee (issue #237). Past an impact
        severity ``E / h ** 1.5`` of ``dent_knee_severity`` (J/mm^1.5; E in
        J, h the laminate thickness in mm) a hemispherical impactor adds
        ``dent_fibre_coeff_mm * (E / h ** 1.5 - dent_knee_severity) ** 2``
        (mm), see :func:`bvidfe.impact.dent_model.dent_estimate`. Measured
        for two presets: AS4/8552 (knee 2.0, coefficient 0.27 mm, Falcó et
        al. 2022) and AS4/3501-6 (knee 1.0 with the same coefficient,
        Portanova's nominal dents). With the default coefficient of 0 there
        is no second regime and the dent above the knee is reported as a
        lower bound: IM7/8552 and T800S/3900-2B set the knee to 3.65 and
        3.6, just past the highest severity their measured dents reach
        without one; the other presets keep the default 1.0, the earliest
        knee measured.
    fiber_break_eta, fiber_break_E_threshold : float
        Fibre-break core radius ``r = fiber_break_eta * sqrt(E -
        fiber_break_E_threshold)`` (mm, E in J), used only by fe3d. Off by
        default (``eta = 0``, threshold 1e9 J) and in every preset.
    soutis_k_s, soutis_m : float
        Soutis CAI knockdown ``1 / (1 + k_s (DPA / A_ref) ** m)``, see
        :func:`bvidfe.failure.soutis_openhole.soutis_cai`. Defaults 4.8
        (calibrated on Lovejoy & Scotti's IM7/8552 and, with its former
        damage area, NCAMP's AS4/8552 CAI data) and 0.5. ``soutis_k_s`` is
        5.5 for AS4/8552, fitted at measured damage areas (issue #233): it
        belongs to that card's ``olsson_alpha``.
    wn_d0_mm : float
        Whitney-Nuismer characteristic distance (mm) of the TAI model;
        default 1.0.
    tai_notch_fraction : float
        Smallest TAI equivalent-hole diameter, as a fraction of the
        delamination footprint width across the load, ``0 < f <= 1``, see
        :func:`bvidfe.failure.soutis_openhole.tai_hole_radius_mm`. Default
        0.05, fitted (with ``wn_d0_mm`` = 1.0) to one measured TAI
        condition (Körbelin et al. 2020, M21/T800S).
    tai_hole_slope_mm, tai_energy_threshold : float
        Growth of the TAI hole with the impact: diameter ``tai_hole_slope_mm
        * (E / h ** 1.5 - tai_energy_threshold)`` (mm; E in J, h the laminate
        thickness in mm), between the smallest hole above and the footprint
        width. Defaults 11.25 mm per J/mm^1.5 and 0.85 J/mm^1.5, fitted to
        Portanova's AS4/3501-6 coupons (NASA CR-198265). The presets without
        tension data take the same values, on the cautious side;
        T800S/3900-2B takes a threshold of 2.9, the lowest that Körbelin et
        al.'s coupons allow (to two digits). A slope of 0 switches the
        growth off.
    tai_dent_hole_mm, tai_dent_exponent : float
        The TAI hole of a damage state without an impact energy (a C-scan):
        diameter ``tai_dent_hole_mm * dent_depth_mm ** tai_dent_exponent``
        (mm), with the same bounds. Defaults 19.0 and 0.87, fitted to the
        nominal dents of the same coupons. 0 switches it off.
    olsson_layer_thickness_mm : float
        Layers of adjacent same-angle plies that are thicker than this on
        average delaminate over a larger area, in proportion: the damage area
        of an impact is multiplied by
        :attr:`bvidfe.core.laminate.Laminate.thick_layer_factor`. Default
        0.25 (issue #233, from tests of five sources); 0 turns it off.
    olsson_onset_share : float
        Share of the onset energy that counts towards the damage area once
        the impact is past it (``>= 0``), see ``olsson_alpha``. At the
        onset the area steps from 0 to ``olsson_alpha * olsson_onset_share *
        E_onset / G_IIc``: the first delamination grows unstably (issue
        #232). Default 1, all of it, so that the area is ``olsson_alpha * E
        / G_IIc``, for the untoughened epoxies (measured on IM7/8552,
        AS4/8552 and AS4/3501-6); 0 for the interlayer-toughened
        T800S/3900-2B, whose measured areas grow from zero.
    fe3d_zone_inplane_factor : float
        fe3d only: in-plane stiffness fraction of the damage zone (every
        ply under the delamination footprints, a soft inclusion), ``0 < f
        <= 1``, see :mod:`bvidfe.analysis.fe_mesh`. In compression it
        scales E11, E22 and G12 of the zone's plies, in tension only E22
        and G12. The value at an impact severity ``E / h ** 1.5`` of 2.5
        J/mm^1.5, and that of a damage state without an impact energy (a
        C-scan). Default 0.19 (``fe_mesh.DAMAGE_ZONE_INPLANE_FACTOR``),
        fitted to 33 measured CAI coupons of three materials (issue #235).
    fe3d_zone_severity_exponent : float
        fe3d only: how fast that factor falls with the severity ``S`` of the
        impact, ``f = fe3d_zone_inplane_factor * (S / 2.5) ** -n``, ``n >=
        0``, with ``S`` held within the tested 0.75 to 4.8 J/mm^1.5
        (``fe_mesh.zone_inplane_factor``). Default 0.4, same fit. 0 gives
        one factor for every impact.
    nu23 : float, optional
        Transverse (2-3) Poisson's ratio of the 3D compliance; ``None``
        resolves (``nu23_resolved``) to ``E22 / (2 G23) - 1``, the value G23
        implies for a transversely isotropic ply.
    Zt, Zc, S13 : float, optional
        Through-thickness strengths and 1-3 shear strength (MPa), see above;
        used by Tsai-Wu only.
    puck_p_nt_plus, puck_p_nt_minus : float
        Puck inclination parameters (``>= 0``), defaults 0.30 / 0.25.

    Raises ``ValueError`` for a non-positive modulus, strength, toughness or
    density, ``nu12`` outside ``(-1, 0.5)``, ``rho`` outside
    ``[1e-7, 1e-5]``, a non-positive ``Zt`` / ``Zc`` / ``S13``, a
    negative Puck parameter, ``olsson_alpha``, ``dent_beta``,
    ``fiber_break_eta`` or ``soutis_k_s``, a non-positive ``dent_gamma``,
    ``soutis_m``, ``wn_d0_mm`` or ``tai_dent_exponent``, a negative
    ``tai_hole_slope_mm``, ``tai_energy_threshold``, ``tai_dent_hole_mm``,
    ``dent_knee_severity``, ``dent_fibre_coeff_mm`` or
    ``olsson_onset_share``, or ``tai_notch_fraction`` or ``fe3d_zone_inplane_factor`` outside
    ``(0, 1]``. Every number must be finite.
    """

    name: str
    E11: float
    E22: float
    nu12: float
    G12: float
    G13: float
    G23: float
    Xt: float
    Xc: float
    Yt: float
    Yc: float
    S12: float
    S23: float
    G_Ic: float
    G_IIc: float
    rho: float
    # Impact-mapping calibration (defaults chosen for typical CFRP; per-material override).
    # olsson_alpha: fraction of the impact energy that goes into mode-II
    # delamination past the onset, DPA = alpha (E - (1 - s) E_onset) / G_IIc
    # with s = olsson_onset_share (below). Fitted to the C-scan areas of
    # Lovejoy & Scotti's eight IM7/8552 CAI coupons (median) with s = 1. Was
    # 0.0855 with s = 0 (0.0865 with the linear plate's onset energy, 0.078
    # while the onset energy was ~10x too low).
    olsson_alpha: float = 0.0765
    # Dent depth d = dent_beta (E - E_onset) ** dent_gamma (mm, J), hemispherical
    # impactor. Log least squares on the positive measured dents of the 8
    # Lovejoy & Scotti IM7/8552 coupons and the 210 hemispherical Hasebe et al.
    # T800S/3900-2B specimens, each dataset weighted equally (0.0441, 0.569
    # with the linear-plate onset energy; 0.0390, 0.601 with the
    # membrane-stiffened one, within 6% of the constants kept): median
    # predicted / measured 1.01 and 0.94. One value serves both materials:
    # fitted on Hasebe alone (0.031, 0.73) it predicts Lovejoy & Scotti at
    # 1.38x; scaling by G_Ic (the earlier form) made that 1.54x.
    # (Was h * 0.05 * ((E - E_onset) / (G_Ic h^2)) ** 0.5, on its h / 2 cap,
    # 8-9x the measured dents.)
    dent_beta: float = 0.044
    dent_gamma: float = 0.57
    fiber_break_eta: float = 0.0
    fiber_break_E_threshold: float = 1e9  # disabled unless explicitly overridden
    # Calibrated on the measured CAI datasets in validation/datasets (NCAMP
    # AS4/8552, Lovejoy & Scotti IM7/8552), with the damage area scaled by the
    # fixed ASTM D7137 coupon area and predicted by the energy balance: 4.8 is
    # the pooled optimum of both tiers (4.7 with the onset energy ~10x too
    # low; unchanged by the membrane-stiffened onset). Kept with the area
    # that steps at the onset (issue #232), where 4.7 is 0.06 points better
    # and the measured areas ask for 4.9 to 5.2. Fitted on NCAMP alone (4.7)
    # it predicts Lovejoy & Scotti at 9.0%; on Lovejoy & Scotti alone (5.2),
    # NCAMP at 6.3%. AS4/8552 has its own area constant and k_s since issue
    # #233 (see its card), so 4.8 now rests on Lovejoy & Scotti alone, which
    # it fits within 0.6 points of their own optimum.
    soutis_k_s: float = 4.8
    soutis_m: float = 0.5
    wn_d0_mm: float = 1.0
    # TAI equivalent hole: diameter = tai_notch_fraction x the delamination
    # footprint width across the load. Delaminations cut no fibres, so the
    # hole stands for the fibre damage under the impactor, a small part of
    # the footprint. Fitted with wn_d0_mm = 1.0 to Korbelin, Dreiner &
    # Fiedler (Compos Part C 3, 2020, 100074): five M21/T800S [45/0/-45/90]2s
    # coupons impacted at 25 J keep 0.889 of their tension strength (0.046
    # fits the mean; rounded to 0.05). One condition, in-sample: see
    # validation/datasets/korbelin_m21_t800s_tai.json.
    tai_notch_fraction: float = 0.05
    # Through-thickness strengths and 1-3 shear (None = transverse-isotropy
    # fallback to Yt / Yc / S12 via the *_resolved properties below).
    Zt: Optional[float] = None
    Zc: Optional[float] = None
    S13: Optional[float] = None
    # Puck (1998) action-plane inclination parameters. Tension (``puck_p_nt_plus``)
    # and compression (``puck_p_nt_minus``) slopes of the master fracture
    # envelope at sigma_n = 0; conservative CFRP/epoxy defaults from
    # Puck-Schürmann 1998 (Composites Sci. Tech. 58, 1045-1067).
    puck_p_nt_plus: float = 0.30
    puck_p_nt_minus: float = 0.25
    # Transverse (2-3 plane) Poisson ratio of the 3D compliance. None = the
    # transversely isotropic value E22 / (2 G23) - 1 implied by G23 (see
    # ``nu23_resolved``); set it when nu23 is measured independently of G23.
    nu23: Optional[float] = None
    # fe3d damage zone: in-plane stiffness fraction of every ply under the
    # delamination footprints (fe_mesh.apply_damage), at the reference impact
    # severity. The default is fe_mesh.DAMAGE_ZONE_INPLANE_FACTOR; see the
    # comment there and validation/README.md (fe3d damage-zone factor). After
    # the older fields, so positional construction is unchanged.
    fe3d_zone_inplane_factor: float = 0.19
    # TAI hole against the impact (issue #229): diameter = tai_hole_slope_mm x
    # (E / h^1.5 - tai_energy_threshold), E in J and h in mm, no smaller than
    # tai_notch_fraction x the footprint width and no larger than that width.
    # Least squares on the log of the twelve knockdowns of Portanova, NASA
    # CR-198265 (AS4/3501-6 uniweave, [45/0/-45/90]ns of 2.3 to 6.8 mm, three
    # damage levels, E / h^1.5 from 1.0 to 4.8): 11.25 and 0.845, MAE 4.0%
    # (4.8% predicting each thickness from the other three, 11.2% each damage
    # level from the other two; 92.4% with the fixed fraction alone). A free
    # exponent of h fits 1.45. The coupon width is assumed (101.6 mm): 76.2
    # and 127 mm give 9.0 / 0.78 and 13.3 / 0.88. The threshold depends on
    # the material and is measured for this one only; see T800S/3900-2B below
    # and docs/physics_models.md.
    tai_hole_slope_mm: float = 11.25
    tai_energy_threshold: float = 0.85
    # The same hole from a measured dent, for a damage state without an impact
    # energy: diameter = tai_dent_hole_mm x dent^tai_dent_exponent (mm). Same
    # coupons, with the report's nominal dents (0.13, 1.0 and 2.5 mm): 19.0
    # and 0.87, MAE 6.1% (7.0% and 18.6% left out as above).
    tai_dent_hole_mm: float = 19.0
    tai_dent_exponent: float = 0.87
    # Dent above the fibre-failure knee (issue #237): past an impact severity
    # E / h^1.5 of dent_knee_severity (J/mm^1.5) a hemispherical impactor adds
    # dent_fibre_coeff_mm x (E / h^1.5 - dent_knee_severity)^2 (mm) to the law
    # above, whose constants are fitted below the knee and fall 2.4 to 18
    # times short of the measured dents of 1 mm or more. Measured for AS4/8552 and
    # AS4/3501-6 only (their presets). The default coefficient of 0 leaves
    # the law as it was and marks the dent above the knee as a lower bound
    # (dent_model.dent_estimate, AnalysisResults.dent_basis); the default
    # knee is the earliest one measured (AS4/3501-6). See
    # validation/README.md (Dent depth).
    dent_knee_severity: float = 1.0
    dent_fibre_coeff_mm: float = 0.0
    # Share of the onset energy that delaminates too once the impact is past
    # it (issue #232): DPA = olsson_alpha (E - (1 - s) E_onset) / G_IIc. The
    # first delamination grows unstably at the threshold load, so measured
    # areas start at several hundred mm^2, not at zero: 814 and 1187 mm^2 at
    # the lowest damaging energies of Sun & Hallett's two IM7/8552 laminates.
    # Fitted on 79 areas of seven sources on IM7/8552, AS4/8552 and
    # AS4/3501-6, one alpha per material: 1.78, and 1.81 on the 56 of
    # laminates without blocked plies. The misfit is flat from 1 to 3 (rms
    # log error 0.331 at 1, 0.322 at the best, 0.398 at 0), and 1 needs no
    # constant: the area is alpha E / G_IIc. Hasebe et al.'s 326
    # T800S/3900-2B areas want 0 (best 0.09), see that preset. See
    # validation/README.md (Damage area at the onset).
    olsson_onset_share: float = 1.0
    # fe3d's damage-zone factor against the impact severity S = E / h^1.5
    # (issue #235): fe3d_zone_inplane_factor * (S / 2.5)^-n. A more severe
    # impact leaves less stiffness in the zone. See
    # fe_mesh.DAMAGE_ZONE_INPLANE_FACTOR for the fit.
    fe3d_zone_severity_exponent: float = 0.4
    # Mean thickness (mm) of the layers of same-angle plies above which the
    # damage area grows in proportion to it (issue #233,
    # Laminate.thick_layer_factor). Areas over those of thinner layers in the
    # same laboratory at the same energy: 0.55 at 0.27 mm (Yamada et al.), 1.1
    # at 0.25 (Sun & Hallett), 3.3 at 0.26 (Sasikumar et al., thin panels of
    # single plies), 1.6 at 0.36 and 2.7 at 0.73 (Gonzalez et al.), 3.1 dry and
    # 1.6 wet at 0.55 (Liv et al.). Typical error over the five a factor 1.65,
    # 2.1 without the rule. The best limit is 0.24, 0.22 to 0.27 with one of
    # them left out. Above 0.27 mm the tests are all of one laboratory
    # (Girona). See validation/README.md (Layers of same-angle plies).
    olsson_layer_thickness_mm: float = 0.25

    def __post_init__(self) -> None:
        # Every numeric field goes through bvidfe._validation so that NaN,
        # +/-inf, bool and str raise a ValueError naming the field; a bare
        # ``v <= 0`` is False for NaN and +inf and a TypeError for str (#168).
        cls = type(self).__name__
        positive_fields = (
            "E11",
            "E22",
            "G12",
            "G13",
            "G23",
            "Xt",
            "Xc",
            "Yt",
            "Yc",
            "S12",
            "S23",
            "G_Ic",
            "G_IIc",
            "rho",
        )
        for k in positive_fields:
            require_positive(getattr(self, k), f"{cls}.{k}")
        for k in ("Zt", "Zc", "S13"):
            v = getattr(self, k)
            if v is not None:
                require_positive(v, f"{cls}.{k}")
        # A negative calibration constant turns a knockdown into a gain or a
        # loss of all strength, or the damage area off, silently (#212).
        for k in (
            "olsson_alpha",
            "dent_beta",
            "fiber_break_eta",
            "soutis_k_s",
            "puck_p_nt_plus",
            "puck_p_nt_minus",
            "tai_hole_slope_mm",
            "tai_energy_threshold",
            "tai_dent_hole_mm",
            "dent_knee_severity",
            "dent_fibre_coeff_mm",
            "olsson_onset_share",
            "fe3d_zone_severity_exponent",
            "olsson_layer_thickness_mm",
        ):
            require_non_negative(getattr(self, k), f"{cls}.{k}")
        for k in ("dent_gamma", "soutis_m", "wn_d0_mm", "tai_dent_exponent"):
            require_positive(getattr(self, k), f"{cls}.{k}")
        for k in (
            "nu12",
            "fiber_break_E_threshold",
            "tai_notch_fraction",
            "fe3d_zone_inplane_factor",
        ):
            require_finite(getattr(self, k), f"{cls}.{k}")
        if self.nu23 is not None:
            require_finite(self.nu23, f"{cls}.nu23")
        store_builtin_numbers(self, *(f.name for f in fields(self) if f.name != "name"))
        for k in ("tai_notch_fraction", "fe3d_zone_inplane_factor"):
            if not 0.0 < getattr(self, k) <= 1.0:
                raise ValueError(f"{cls}.{k} must be in (0, 1] (got {getattr(self, k)})")
        if not -1.0 < self.nu12 < 0.5:
            raise ValueError(f"{cls}.nu12 out of physical range (-1, 0.5) (got {self.nu12})")
        nu23 = self.nu23_resolved
        source = "nu23" if self.nu23 is not None else "nu23 = E22 / (2 G23) - 1"
        if not -1.0 < nu23 < 1.0:
            raise ValueError(
                f"{source} = {nu23:.3g} is outside (-1, 1); "
                "set nu23 explicitly or check E22 and G23"
            )
        # Positive-definite 3D compliance (Lempriere 1968): with E33 = E22 and
        # nu13 = nu12, the normal block is positive definite iff
        # (1 + nu23) (1 - nu23 - 2 nu12 nu21) > 0.
        if 1.0 - nu23 - 2.0 * self.nu12 * self.nu21 <= 0.0:
            raise ValueError(
                f"{source} = {nu23:.3g} with nu12 = {self.nu12} gives a 3D compliance "
                "that is not positive definite (need nu23 < 1 - 2 nu12 nu21)"
            )
        # rho is kg/mm^3; realistic engineering materials span ~[1e-7, 1e-5]
        # (0.1 .. 10 g/cm^3). A value outside this range almost always means
        # the user followed the old (wrong) "t/mm^3" docstring and is 1000x
        # off, which silently corrupts the impact-mapping mass ratio.
        if not 1e-7 <= self.rho <= 1e-5:
            raise ValueError(
                f"{cls}.rho={self.rho} kg/mm^3 is outside the realistic range "
                f"[1e-7, 1e-5] (0.1-10 g/cm^3). Note rho is kg/mm^3, "
                f"e.g. 1.58e-6 for CFRP."
            )

    @property
    def nu21(self) -> float:
        return self.nu12 * self.E22 / self.E11

    @property
    def nu23_resolved(self) -> float:
        """Transverse Poisson ratio nu23 of the 3D compliance. Falls back to
        the transversely isotropic value ``E22 / (2 G23) - 1`` when not set."""
        if self.nu23 is not None:
            return self.nu23
        return self.E22 / (2.0 * self.G23) - 1.0

    @property
    def Zt_resolved(self) -> float:
        """Through-thickness tensile strength; falls back to Yt under
        transverse isotropy when not explicitly set."""
        return self.Yt if self.Zt is None else self.Zt

    @property
    def Zc_resolved(self) -> float:
        """Through-thickness compressive strength; falls back to Yc under
        transverse isotropy when not explicitly set."""
        return self.Yc if self.Zc is None else self.Zc

    @property
    def S13_resolved(self) -> float:
        """1-3 plane shear strength; falls back to S12 under transverse
        isotropy when not explicitly set."""
        return self.S12 if self.S13 is None else self.S13

    def get_compliance_matrix(self) -> np.ndarray:
        """Return the 6x6 orthotropic compliance matrix in Voigt notation
        (engineering shear strains), material frame.

        Transversely isotropic in the 2-3 plane for the moduli: E33 = E22,
        nu13 = nu12. The 2-3 coupling uses ``nu23_resolved`` (about 0.3-0.7
        for CFRP), not nu21 = nu12 E22 / E11 (about 0.02), which is the
        minor 1-2 ratio. Plane-stress CLT does not use this matrix.
        """
        S = np.zeros((6, 6))
        S[0, 0] = 1.0 / self.E11
        S[1, 1] = 1.0 / self.E22
        S[2, 2] = 1.0 / self.E22
        S[0, 1] = S[1, 0] = -self.nu12 / self.E11
        S[0, 2] = S[2, 0] = -self.nu12 / self.E11
        S[1, 2] = S[2, 1] = -self.nu23_resolved / self.E22
        S[3, 3] = 1.0 / self.G23
        S[4, 4] = 1.0 / self.G13
        S[5, 5] = 1.0 / self.G12
        return S

    def get_stiffness_matrix(self) -> np.ndarray:
        """Return the 6x6 orthotropic stiffness matrix (inverse of compliance)."""
        return np.linalg.inv(self.get_compliance_matrix())


#: Built-in presets by name: ``"AS4/3501-6"``, ``"AS4/8552"``, ``"IM7/8552"``,
#: ``"T700/2510"``, ``"T800S/3900-2B"`` and ``"T800/epoxy"``. Pass a name as
#: ``AnalysisConfig.material``; to change a value, copy a preset with
#: ``dataclasses.replace(MATERIAL_LIBRARY["IM7/8552"], name="...", ...)``
#: rather than mutating the shared instance. AS4/8552, IM7/8552 and
#: T800S/3900-2B cite their sources below, AS4/3501-6 its toughness; the rest
#: are generic values.
MATERIAL_LIBRARY: dict[str, OrthotropicMaterial] = {
    "AS4/3501-6": OrthotropicMaterial(
        name="AS4/3501-6",
        E11=138000,
        E22=9000,
        nu12=0.30,
        G12=6900,
        G13=6900,
        G23=3450,
        Xt=2280,
        Xc=1440,
        Yt=57,
        Yc=228,
        S12=71,
        S23=50,
        # Interlaminar toughness (issue #231): the mixed-mode bending tests
        # NASA fitted for this material, G_c = 0.082 + 0.473 (G_shear /
        # G_T)^1.75 kJ/m^2 (Reeder, Song, Chunchu & Ambur, AIAA 2002-1746,
        # NTRS 20030005487, Fig. 2; data of Reeder 1992 re-reduced to ASTM
        # D6671), so G_Ic = 0.082 and G_IIc = 0.555 N/mm. Up to 0.3.0 the card
        # had 0.26 and 1.0, generic values without a source, 2-3 times these.
        G_Ic=0.082,
        G_IIc=0.555,
        rho=1.58e-6,
        # Fitted with that toughness to the 22 measured damage areas on this
        # material (Poe et al. 1991, 7; Portanova 1995, 12; Demuts et al.
        # 1992, 3 laminate means): median predicted / measured 1.00 over all
        # (0.90, 1.14 and 0.67 per source). Was 0.048 without the onset's
        # share of the energy (olsson_onset_share = 0). Poe et al.'s 7.0 mm plate
        # starts to delaminate at 7.1-7.5 kN in static indentation: the
        # threshold load is 10.0 kN (was 13.4) and the onset energy 4.0 J
        # (was 6.9, above an impact that left 806 mm^2 of damage).
        olsson_alpha=0.0393,
        # Dent knee fitted to the nominal dents of Portanova's coupons (NASA
        # CR-198265: 0.13, 1.0 and 2.5 mm on [45/0/-45/90]ns of 2.3 to 6.8 mm)
        # with the AS4/8552 coefficient: least squares 1.12, any knee from
        # 0.85 to 1.3 within 5% of it. The dents are the report's targets per
        # damage level, not measurements per panel.
        dent_knee_severity=1.0,
        dent_fibre_coeff_mm=0.27,
    ),
    # Hexcel 8552 AS4 unidirectional tape. E11, E22, nu12, G12, strengths and
    # density: NCAMP CAM-RP-2010-002 Rev A (2011), Table 2-1, RTD means
    # (fiber-dominated values normalized to CPT = 0.0074 in = 0.188 mm); S12 is
    # F12s at 5% strain. Xt is NCAMP's F1tu derived from the [0/90] cross-ply
    # tension tests with the back-out factor (271.47 ksi), the 0 deg ply
    # strength as realised inside a laminate; the unidirectional-coupon value
    # (289.47 ksi = 1996 MPa) overpredicted NCAMP's unnotched multidirectional
    # tension strengths. G23 = E22 / (2 (1 + nu23)) with nu23 = 0.45 measured on
    # AS4/8552 by Gonzalez et al. (Compos Sci Technol 71, 2011). S23 is the
    # LaRC03 transverse shear strength from Yc at a 53 deg fracture plane
    # (Davila, Camanho & Rose, J Compos Mater 39, 2005). G_Ic and G_IIc are the
    # IM7/8552 values (same 8552 matrix), as Gonzalez et al. (Compos Struct 94,
    # 2012) use for AS4/8552.
    "AS4/8552": OrthotropicMaterial(
        name="AS4/8552",
        E11=127300,
        E22=9240,
        nu12=0.30,
        G12=4830,
        G13=4830,
        G23=3186,
        Xt=1872,
        Xc=1398,
        Yt=64,
        Yc=268,
        S12=92,
        S23=101,
        G_Ic=0.28,
        G_IIc=0.79,
        rho=1.59e-6,
        # Damage area (issue #233): the median predicted / measured area is 1
        # at 0.0539 over Falco et al.'s 21 unperforated coupons (Compos Struct
        # 287, 2022, 115278, Fig. 5; 0.0513 alone) and Gonzalez et al.'s four
        # without clustered plies (Compos Struct 94, 2012; 0.0547 alone). It
        # was 1.41 at the default 0.0765. Clustered plies delaminate more:
        # theirs ask for 0.089 (pairs) and 0.141 (fours).
        olsson_alpha=0.054,
        # The strength constant at measured areas: 5.7 on NCAMP's seven
        # coupons, with Falco et al.'s area for the same layup (2,011 mm^2 at
        # 30 J; NCAMP reports none), and 5.2 on Gonzalez et al.'s four.
        # Between the two; at the default 4.8 NCAMP is 11.7% too strong there.
        soutis_k_s=5.5,
        # Dent knee and coefficient: log least squares on the 40 dents of
        # Falco et al. (Compos Struct 287, 2022, 115278, Fig. 2(a)), five
        # AS4/8552 laminates of 2.9 to 6.3 mm struck at 6 to 70 J (2.00 and
        # 0.272; typical error 1.5x against 2.8x without the second regime).
        dent_knee_severity=2.0,
        dent_fibre_coeff_mm=0.27,
    ),
    # Xt is NCAMP's F1tu derived from the [0/90] cross-ply tension tests with
    # the back-out factor: CAM-RP-2009-015 Rev B (2019), Table 2-1, RTD,
    # normalized (324.62 ksi), as for AS4/8552. The other constants are generic
    # IM7/8552 values, not NCAMP's.
    "IM7/8552": OrthotropicMaterial(
        name="IM7/8552",
        E11=165000,
        E22=8400,
        nu12=0.34,
        G12=5600,
        G13=5600,
        G23=2800,
        Xt=2238,
        Xc=1590,
        Yt=73,
        Yc=185,
        S12=90,
        S23=55,
        G_Ic=0.28,
        G_IIc=0.79,
        rho=1.57e-6,
        # Dent: no knee up to here. Lovejoy & Scotti's dents (E / h^1.5 of
        # 3.22 to 3.63, 15.9 mm tup) follow the law below the knee at 1.01x,
        # so the knee is above 3.63; past 3.65 the dent is a lower bound.
        dent_knee_severity=3.65,
    ),
    "T700/2510": OrthotropicMaterial(
        name="T700/2510",
        E11=127000,
        E22=8400,
        nu12=0.31,
        G12=4200,
        G13=4200,
        G23=2500,
        Xt=2100,
        Xc=1200,
        Yt=58,
        Yc=175,
        S12=66,
        S23=45,
        G_Ic=0.22,
        G_IIc=0.60,
        rho=1.55e-6,
    ),
    # Toray T800S/3900-2B unidirectional tape (interlayer-toughened). E11, E22,
    # nu12, G12, G_Ic and G_IIc: Hasebe et al., Data in Brief 60 (2025) 111509,
    # Table 1. Strengths and density: Toray 3900 prepreg data sheet
    # (Rev. 7.30.2020), P2362W-19L T800S-24K UD, RTA. Hasebe's Table 1 gives
    # Xc = 719.4 MPa, under half the data sheet's ASTM D6641 1779 MPa, with no
    # test method; the data sheet value is used. G23 and S23 as for AS4/8552
    # (nu23 = 0.45; LaRC03 from Yc). olsson_alpha is fitted to the projected
    # delamination areas Hasebe et al. measured on their quasi-isotropic
    # laminates struck by the 12.7 mm hemisphere (median of 38 specimens),
    # with olsson_onset_share = 0: fitted freely the share is 0.09 on their
    # 326 areas above the onset, and the default 1 raises the typical error
    # from 1.36x to 1.43x. The interlayer-toughened delamination grows from
    # zero, and slower: the untoughened constants overpredict it.
    # Over the 329 specimens in validation/datasets with a measured area it
    # predicts the area at a median 1.03x (0.77-1.26x per layup).
    "T800S/3900-2B": OrthotropicMaterial(
        name="T800S/3900-2B",
        E11=153000,
        E22=8000,
        nu12=0.34,
        G12=4030,
        G13=4030,
        G23=2759,
        Xt=3006,
        Xc=1779,
        Yt=60.8,
        Yc=216,
        S12=68.9,
        S23=81,
        G_Ic=0.54,
        G_IIc=1.64,
        rho=1.54e-6,
        olsson_alpha=0.0605,
        olsson_onset_share=0.0,
        # TAI: the threshold at which the grown hole of Korbelin et al.'s five
        # M21/T800S coupons (25 J on 4.08 mm, E / h^1.5 = 3.03, 0.889 of the
        # tension strength kept) equals the smallest one, the 1.50 mm that
        # tai_notch_fraction is fitted to on them. With the default 0.85 they
        # would keep 0.33. One condition, on a proxy card: a lower bound.
        tai_energy_threshold=2.9,
        # Dent: no knee up to here either. Hasebe et al.'s hemispherical
        # dents reach E / h^1.5 = 3.58 on the law below the knee (median
        # 0.99x); past 3.6 the dent is a lower bound.
        dent_knee_severity=3.6,
    ),
    "T800/epoxy": OrthotropicMaterial(
        name="T800/epoxy",
        E11=155000,
        E22=8500,
        nu12=0.33,
        G12=5000,
        G13=5000,
        G23=2600,
        Xt=2700,
        Xc=1680,
        Yt=68,
        Yc=200,
        S12=85,
        S23=52,
        G_Ic=0.25,
        G_IIc=0.70,
        rho=1.58e-6,
    ),
}
