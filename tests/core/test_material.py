import pytest
from bvidfe.core.material import OrthotropicMaterial, MATERIAL_LIBRARY


def test_material_library_has_six_presets():
    for name in ["AS4/3501-6", "AS4/8552", "IM7/8552", "T700/2510", "T800S/3900-2B", "T800/epoxy"]:
        assert name in MATERIAL_LIBRARY
        m = MATERIAL_LIBRARY[name]
        assert isinstance(m, OrthotropicMaterial)
        assert m.E11 > m.E22 > 0


def test_orthotropic_material_stiffness_matrix_is_symmetric():
    m = MATERIAL_LIBRARY["IM7/8552"]
    C = m.get_stiffness_matrix()  # 6x6
    assert C.shape == (6, 6)
    import numpy as np

    assert np.allclose(C, C.T, atol=1e-6)


def test_material_rejects_negative_modulus():
    with pytest.raises(ValueError):
        OrthotropicMaterial(
            name="bad",
            E11=-1.0,
            E22=10.0,
            nu12=0.3,
            G12=5.0,
            G13=5.0,
            G23=3.0,
            Xt=1.0,
            Xc=1.0,
            Yt=1.0,
            Yc=1.0,
            S12=1.0,
            S23=1.0,
            G_Ic=0.1,
            G_IIc=0.5,
            rho=1.6e-6,
        )


@pytest.mark.parametrize("name", sorted(MATERIAL_LIBRARY))
def test_preset_name_matches_key_and_compliance_inverts_stiffness(name):
    import numpy as np

    m = MATERIAL_LIBRARY[name]
    assert m.name == name
    S, C = m.get_compliance_matrix(), m.get_stiffness_matrix()
    assert S.shape == C.shape == (6, 6)
    np.testing.assert_allclose(S @ C, np.eye(6), atol=1e-9)


_KSI = 6.894757  # MPa
_MSI = 6894.757  # MPa


def test_as4_8552_lamina_properties_are_ncamp_rtd_values():
    """NCAMP CAM-RP-2010-002 Rev A, Table 2-1, RTD means normalized to
    CPT = 0.0074 in where NCAMP normalizes (fiber-dominated properties). Xt
    is F1tu derived from the [0/90] cross-ply with the back-out factor, not
    from the unidirectional coupons (289.47 ksi)."""
    m = MATERIAL_LIBRARY["AS4/8552"]
    assert m.E11 == pytest.approx(18.46 * _MSI, rel=1e-3)
    assert m.E22 == pytest.approx(1.34 * _MSI, rel=1e-3)
    assert m.nu12 == pytest.approx(0.302, abs=0.005)
    assert m.G12 == pytest.approx(0.70 * _MSI, rel=1e-3)
    assert m.Xt == pytest.approx(271.47 * _KSI, rel=1e-3)
    assert m.Xc == pytest.approx(202.70 * _KSI, rel=1e-3)
    assert m.Yt == pytest.approx(9.27 * _KSI, rel=1e-2)
    assert m.Yc == pytest.approx(38.85 * _KSI, rel=1e-3)
    assert m.S12 == pytest.approx(13.28 * _KSI, rel=1e-2)
    # Laminate density 1.58-1.60 g/cc across the NCAMP panels.
    assert 1.58e-6 <= m.rho <= 1.60e-6


def test_im7_8552_xt_is_the_ncamp_cross_ply_back_out_value():
    """NCAMP CAM-RP-2009-015 Rev B, Table 2-1, RTD, normalized F1tu from UNT0."""
    assert MATERIAL_LIBRARY["IM7/8552"].Xt == pytest.approx(324.62 * _KSI, rel=1e-3)


def test_t800s_3900_2b_constants_match_their_sources():
    import math

    m = MATERIAL_LIBRARY["T800S/3900-2B"]
    # Hasebe et al., Data in Brief 60 (2025) 111509, Table 1.
    assert (m.E11, m.E22, m.nu12, m.G12) == (153000, 8000, 0.34, 4030)
    assert (m.G_Ic, m.G_IIc) == (0.54, 1.64)
    # Toray 3900 data sheet, P2362W-19L T800S-24K UD, RTA; density 1.54 g/cc.
    assert (m.Xt, m.Xc, m.Yt, m.Yc, m.S12) == (3006, 1779, 60.8, 216, 68.9)
    assert m.rho == 1.54e-6
    # Derived as for AS4/8552: nu23 = 0.45 and the LaRC03 S23 from Yc.
    assert m.G13 == m.G12
    assert m.G23 == pytest.approx(m.E22 / (2 * (1 + 0.45)), rel=1e-3)
    a0 = math.radians(53.0)
    S_T = m.Yc * math.cos(a0) * (math.sin(a0) + math.cos(a0) / math.tan(2 * a0))
    assert m.S23 == pytest.approx(S_T, rel=1e-2)
    # Fitted to Hasebe et al.'s C-scan areas (see validation/README.md),
    # which grow from zero at the onset (issue #232).
    assert (m.olsson_alpha, m.olsson_onset_share) == (0.0605, 0.0)


def test_as4_3501_6_toughness_is_nasas_measured_fit():
    """Issue #231: the mixed-mode fit of Reeder et al. (AIAA 2002-1746,
    Fig. 2), G_c = 0.082 + 0.473 (G_shear / G_T)^1.75 kJ/m^2. The card had
    0.26 and 1.0, generic values 2-3 times these."""
    m = MATERIAL_LIBRARY["AS4/3501-6"]
    assert m.G_Ic == 0.082
    assert m.G_IIc == pytest.approx(0.082 + 0.473)
    # Fitted with that toughness to the measured damage areas on this
    # material, all of the impact energy counting past the onset
    # (validation/README.md, issue #232).
    assert (m.olsson_alpha, m.olsson_onset_share) == (0.0393, 1.0)


def test_only_the_interlayer_toughened_preset_grows_from_zero():
    """Issue #232: measured on IM7/8552, AS4/8552 and AS4/3501-6 (share 1)
    and on T800S/3900-2B (share 0); the other presets take the default."""
    shares = {name: m.olsson_onset_share for name, m in MATERIAL_LIBRARY.items()}
    assert shares.pop("T800S/3900-2B") == 0.0
    assert set(shares.values()) == {1.0}


def test_as4_3501_6_onset_on_poes_plate():
    """Poe et al.'s 7.0 mm [45/0/-45/90]6s plate on a clamped 127 mm square
    opening: static indentation brackets the first delamination at 7.1-7.5
    kN, and an impact of 6.78 J left 806 mm^2 of damage. Threshold load 10.0
    kN and onset 4.0 J with the measured toughness (13.4 kN and 6.9 J, above
    that impact, with the generic one)."""
    from dataclasses import replace

    from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
    from bvidfe.core.laminate import Laminate
    from bvidfe.impact.olsson import onset_energy, threshold_load

    pan, imp = PanelGeometry(127.0, 127.0, boundary="clamped"), ImpactorGeometry(12.7)
    layup = [45, 0, -45, 90] * 6 + [90, -45, 0, 45] * 6
    m = MATERIAL_LIBRARY["AS4/3501-6"]
    lam = Laminate(m, layup, 7.0 / 48)
    assert threshold_load(lam, pan, imp) == pytest.approx(9963, rel=2e-3)
    assert onset_energy(lam, pan, imp) == pytest.approx(3.98, abs=0.02)
    old = Laminate(replace(m, G_Ic=0.26, G_IIc=1.0), layup, 7.0 / 48)
    assert threshold_load(old, pan, imp) == pytest.approx(13373, rel=2e-3)
    assert onset_energy(old, pan, imp) == pytest.approx(6.85, abs=0.02)
    assert onset_energy(lam, pan, imp) < 6.78 < onset_energy(old, pan, imp)


def test_as4_8552_derived_constants():
    import math

    m = MATERIAL_LIBRARY["AS4/8552"]
    # Transverse isotropy with nu23 = 0.45 (Gonzalez et al., AS4/8552).
    assert m.G13 == m.G12
    assert m.G23 == pytest.approx(m.E22 / (2 * (1 + 0.45)), rel=1e-3)
    # LaRC03 transverse shear strength from Yc at a 53 deg fracture plane.
    a0 = math.radians(53.0)
    S_T = m.Yc * math.cos(a0) * (math.sin(a0) + math.cos(a0) / math.tan(2 * a0))
    assert m.S23 == pytest.approx(S_T, rel=1e-2)
    # Same 8552 matrix: the IM7/8552 toughnesses, as the Girona AS4/8552
    # CAI simulations use.
    assert (m.G_Ic, m.G_IIc) == (0.28, 0.79)


def test_fe3d_zone_inplane_factor_presets():
    """One value for every preset, fe_mesh.DAMAGE_ZONE_INPLANE_FACTOR: the
    factor follows the severity of the impact, not the material
    (validation/README.md, fe3d damage-zone factor)."""
    from bvidfe.analysis.fe_mesh import DAMAGE_ZONE_INPLANE_FACTOR

    field = OrthotropicMaterial.__dataclass_fields__["fe3d_zone_inplane_factor"]
    assert field.default == DAMAGE_ZONE_INPLANE_FACTOR == 0.19
    assert {m.fe3d_zone_inplane_factor for m in MATERIAL_LIBRARY.values()} == {0.19}
    assert {m.fe3d_zone_severity_exponent for m in MATERIAL_LIBRARY.values()} == {0.4}


def test_as4_8552_has_its_own_area_and_strength_constants():
    """Issue #233: fitted to measured areas and strengths on that material;
    the other presets keep theirs."""
    m = MATERIAL_LIBRARY["AS4/8552"]
    assert (m.olsson_alpha, m.soutis_k_s) == (0.054, 5.5)
    assert {k: v.soutis_k_s for k, v in MATERIAL_LIBRARY.items() if v.soutis_k_s != 4.8} == {
        "AS4/8552": 5.5
    }


# --- 3D compliance: nu23 ------------------------------------------------------


def _mat(**kw):
    base = dict(
        name="t",
        E11=140000.0,
        E22=9000.0,
        nu12=0.3,
        G12=5000.0,
        G13=5000.0,
        G23=3000.0,
        Xt=2000.0,
        Xc=1500.0,
        Yt=60.0,
        Yc=200.0,
        S12=90.0,
        S23=60.0,
        G_Ic=0.3,
        G_IIc=0.8,
        rho=1.6e-6,
    )
    base.update(kw)
    return OrthotropicMaterial(**base)


def test_nu23_defaults_to_the_transversely_isotropic_value_from_g23():
    m = _mat()
    assert m.nu23 is None
    assert m.nu23_resolved == pytest.approx(9000.0 / (2 * 3000.0) - 1.0)  # 0.5
    assert _mat(nu23=0.4).nu23_resolved == 0.4


def test_as4_8552_nu23_is_the_measured_value_its_g23_was_derived_from():
    """G23 = E22 / (2 (1 + nu23)) with nu23 = 0.45 (Gonzalez et al. 2011)."""
    assert MATERIAL_LIBRARY["AS4/8552"].nu23_resolved == pytest.approx(0.45, abs=0.002)


@pytest.mark.parametrize("name", sorted(MATERIAL_LIBRARY))
def test_compliance_uses_nu23_not_nu21(name):
    import numpy as np

    m = MATERIAL_LIBRARY[name]
    S = m.get_compliance_matrix()
    np.testing.assert_array_equal(S, S.T)
    assert S[1, 2] == pytest.approx(-m.nu23_resolved / m.E22)
    assert 0.25 < m.nu23_resolved < 0.75  # CFRP range; nu21 is ~0.02
    # Positive definite compliance and stiffness.
    assert np.linalg.eigvalsh(S).min() > 0
    assert np.linalg.eigvalsh(m.get_stiffness_matrix()).min() > 0


def test_transverse_isotropy_g23_matches_the_stiffness_23_plane():
    """In the 2-3 plane the stiffness is isotropic: C44 = (C22 - C23) / 2 = G23."""
    m = MATERIAL_LIBRARY["IM7/8552"]
    C = m.get_stiffness_matrix()
    assert (C[1, 1] - C[1, 2]) / 2 == pytest.approx(m.G23, rel=1e-9)
    assert C[3, 3] == pytest.approx(m.G23, rel=1e-12)


@pytest.mark.parametrize("nu23", [1.0, -1.0, 1.5])
def test_nu23_out_of_range_is_rejected(nu23):
    with pytest.raises(ValueError, match="nu23"):
        _mat(nu23=nu23)


def test_g23_implying_nu23_above_one_is_rejected():
    with pytest.raises(ValueError, match="E22 / \\(2 G23\\)"):
        _mat(G23=2000.0)  # nu23 = 1.25


def test_nu23_that_breaks_positive_definiteness_is_rejected():
    # 1 - nu23 - 2 nu12 nu21 <= 0 with a high-nu21 (low-anisotropy) ply.
    with pytest.raises(ValueError, match="positive definite"):
        _mat(E11=10000.0, E22=9000.0, nu12=0.45, nu23=0.65)


def test_plane_stress_clt_is_independent_of_nu23():
    import numpy as np

    from bvidfe.core.laminate import Laminate

    layup = [0, 45, -45, 90, 90, -45, 45, 0]
    a = Laminate(_mat(nu23=0.05), layup, 0.15)
    b = Laminate(_mat(nu23=0.6), layup, 0.15)
    for ma, mb in zip(a.abd_matrices(), b.abd_matrices()):
        np.testing.assert_array_equal(ma, mb)
    assert a.effective_engineering_constants() == b.effective_engineering_constants()
