#!/usr/bin/env python3
"""
efficiency_mc.py - minimal Monte-Carlo core for the efficiency SIM (stage 2).

Independent re-implementation of the photon physics needed for a coarse
efficiency estimate: Klein-Nishina Compton scattering, photoelectric
absorption, pair production. The logic is INSPIRED by GEANT4's published
parameterisations, but NO GEANT4 code is copied (SCANOSS rule, user
26.12.): the cross-section inputs below are our own compact tables and
analytic formulas written for this module.

Model (documented simplifications):
  * photons only, no electron transport; a photon counts as FULL-ENERGY if
    all of its energy is deposited inside the crystal (photoelectric, or
    Compton+capture, or pair: E-1.022 MeV at the pair vertex PLUS both
    annihilation quanta captured in the crystal - bugfix 27.12.: the
    quanta are tracked as separate photons, no full-energy credit at the
    vertex any more).
  * geometry = the axisymmetric setup of the SIM module: sample annulus
    around a central well tube, well wall, crystal cylinder. Shield/copper/
    can are NOT in the primary path (sample->crystal is direct); their
    scatter contribution is negligible for net spectra (user 26.12.).
  * cross-section tables: approximate mass attenuation values (photo +
    total) for the materials in use, log-log interpolated; accuracy ~+-20%.

Accuracy expectation: factor ~1.5-2 on ABSOLUTE efficiency; the curve SHAPE
is the reliable part (that is what the calibration transfer uses).
"""

from __future__ import annotations

import math
import random
from typing import Callable, Dict, List, Optional, Tuple

# --------------------------------------------------------------------------
# material data: (energy MeV, mu/rho cm2/g) - approximate NIST-style values,
# our own compact table. "pe" = photoelectric part; Compton = total - pe.
# --------------------------------------------------------------------------

_MU_ORGANIC = [   # water-like: soil/forest/sand/organics/PETG/PS/PE/PP/PLA
    # 30 keV point added 27.12.: the grid starts at 30 keV and clamping to
    # 50 keV hid the low-energy sample attenuation (flat 30-100 keV region)
    (0.03, 0.376), (0.05, 0.226), (0.1, 0.171), (0.15, 0.151),
    (0.2, 0.139), (0.3, 0.120),
    (0.4, 0.108), (0.5, 0.098), (0.662, 0.087), (0.8, 0.079), (1.0, 0.070),
    (1.5, 0.055), (2.0, 0.048), (3.0, 0.039)]
_PE_ORGANIC = [
    (0.03, 0.190), (0.05, 0.050), (0.1, 0.0034), (0.2, 0.0008),
    (0.3, 0.0003),
    (0.662, 0.00005), (1.0, 0.00002), (2.0, 0.00001), (3.0, 0.000005)]
_MU_CSI = [
    (0.05, 10.9), (0.1, 2.6), (0.15, 1.1), (0.2, 0.65), (0.3, 0.32),
    (0.4, 0.20), (0.5, 0.14), (0.662, 0.087), (0.8, 0.072), (1.0, 0.060),
    (1.5, 0.045), (2.0, 0.038), (3.0, 0.031)]
_PE_CSI = [
    (0.05, 9.0), (0.1, 2.5), (0.15, 1.0), (0.2, 0.5), (0.3, 0.22),
    (0.4, 0.12), (0.5, 0.07), (0.662, 0.035), (0.8, 0.02), (1.0, 0.012),
    (1.5, 0.005), (2.0, 0.003), (3.0, 0.002)]
_MU_NAI = [
    (0.05, 6.0), (0.1, 1.8), (0.15, 0.75), (0.2, 0.42), (0.3, 0.20),
    (0.4, 0.12), (0.5, 0.085), (0.662, 0.082), (0.8, 0.068), (1.0, 0.057),
    (1.5, 0.043), (2.0, 0.036), (3.0, 0.029)]
_PE_NAI = [
    (0.05, 4.6), (0.1, 1.6), (0.15, 0.62), (0.2, 0.32), (0.3, 0.13),
    (0.4, 0.06), (0.5, 0.033), (0.662, 0.014), (0.8, 0.008), (1.0, 0.005),
    (1.5, 0.002), (2.0, 0.0012), (3.0, 0.0008)]

MU_TABLES: Dict[str, list] = {"organic": _MU_ORGANIC, "csi": _MU_CSI,
                              "nai": _MU_NAI}
PE_TABLES: Dict[str, list] = {"organic": _PE_ORGANIC, "csi": _PE_CSI,
                              "nai": _PE_NAI}
# pair production (mu/rho cm2/g), threshold 1.022 MeV - approximate
# NIST-style values, same accuracy class as the tables above. BUGFIX
# 27.12.: the old Z^2 screened-field fit was ~500-1000x too high (e.g.
# 2.7 cm2/g for organic at 1.5 MeV instead of ~0.003) -> above 1.022 MeV
# every photon paired inside the sample and the efficiency curve collapsed
# to zero ("Kliff" at ~1 MeV).
_PP_ORGANIC = [(1.022, 0.0), (1.5, 0.0026), (2.0, 0.0031), (3.0, 0.0039),
               (5.0, 0.0052)]
_PP_CSI = [(1.022, 0.0), (1.5, 0.0086), (2.0, 0.0102), (3.0, 0.0129),
           (5.0, 0.0171)]
_PP_NAI = [(1.022, 0.0), (1.5, 0.0027), (2.0, 0.0032), (3.0, 0.0040),
           (5.0, 0.0053)]
PP_TABLES: Dict[str, list] = {"organic": _PP_ORGANIC, "csi": _PP_CSI,
                              "nai": _PP_NAI}
RHO = {"organic": 1.0, "csi": 4.51, "nai": 3.67}

# --------------------------------------------------------------------------
# aluminium crystal casing (user 27.12.)
# --------------------------------------------------------------------------
# The CsI crystal sits in an aluminium tube (wall 1.5 mm; inside: foam +
# insulating tape that hold the crystal - ignored here, its density is
# air-like: <0.5% effect). The casing attenuation is computed EXACTLY from
# Klein-Nishina x electron density (Z/A = 13/26.98) - no table needed. The
# photoelectric part is <1% of the total above ~100 keV (the energies that
# matter for the full-energy peak) and pair production is negligible for
# Z=13 -> both taken as 0 (documented approximation; the casing is a thin
# refinement, this keeps it honest and table-free).
AL_ZA = 13.0 / 26.98
AL_RHO = 2.70          # g/cm3


def mu_al_casing(e_mev: float) -> float:
    """Al casing attenuation in mm^-1 (Compton, exact via Klein-Nishina)."""
    return AL_ZA * 6.02214076e23 * kn_total(e_mev) * AL_RHO * 0.1

# --------------------------------------------------------------------------
# lead shot / LeadBB packing model (user 27.12.)
# --------------------------------------------------------------------------
# A castle filled with lead spheres (LeadBB / shot) is NOT solid lead: the
# spheres pack randomly and leave voids, so the shield's effective (bulk)
# density is lower than solid lead:
#
#     rho_eff(d) = phi(d) * rho_Pb        (rho_Pb = 11.35 g/cm3)
#
# Packing fraction phi(d) - documented model:
#   * IDEAL monodisperse spheres are scale-invariant: random LOOSE packing
#     (poured in) phi_RLP = 0.60, random CLOSE packing (settled/vibrated)
#     phi_RCP = 0.64 - INDEPENDENT of the diameter (classical result;
#     e.g. Scott & Kilgour 1969; Donev et al. 2004). Coarse, narrow-grade
#     BB therefore sit near this limit (~0.62-0.64).
#   * REAL shot lots are GRADED (a size distribution): finer grades carry
#     relatively more fines that fill the interstices between the spheres,
#     pushing phi above the monodisperse limit. Modelled as a smooth
#     interpolation from phi_GRADED (fine shot, d -> 0) down to phi_RLP
#     (coarse BB):
#
#         phi(d) = phi_RLP + (phi_GRADED - phi_RLP) / (1 + (d/d_gr)^p)
#
#     phi_GRADED = 0.78 (best graded fine shot; ~8.8 g/cm3 bulk - measured
#     lead-shot shielding grades land at ~85-90% of solid lead),
#     d_gr = 1.6 mm, p = 1.2 (fit to commercial shot grades: fine shot
#     #10-#12 (~1.5-2 mm) near the top, BB (~4.5 mm) near RCP).
#   Examples: d=1 mm -> phi 0.71 (8.1 g/cm3); d=2.5 mm -> 0.67 (7.6);
#     d=4.5 mm (BB) -> 0.64 (7.3); d=8 mm -> 0.62 (7.0).
# NOTE: in this MC core the shield is NOT in the primary photon path
# (sample -> well -> crystal is direct), so the shot density does not
# change the EFFICIENCY curve - it would matter in a full-transport
# (scatter/background) model. The model is provided so the value is
# correct whenever the shield enters the transport, and the GUI reports
# it when the user confirms a Lead shot part.
RHO_PB = 11.35
PHI_RLP = 0.60
PHI_RCP = 0.64
PHI_GRADED = 0.78
D_GRADED_MM = 1.6
P_GRADED = 1.2


def leadshot_packing(d_mm: float) -> float:
    """Packing fraction [0.60..0.78] of a lead-sphere (LeadBB) filling."""
    d = max(0.1, float(d_mm))
    return PHI_RLP + (PHI_GRADED - PHI_RLP) / (
        1.0 + (d / D_GRADED_MM) ** P_GRADED)


def leadshot_density(d_mm: float) -> float:
    """Effective bulk density [g/cm3] of lead shot of diameter d_mm."""
    return leadshot_packing(d_mm) * RHO_PB


def _interp(table: List[Tuple[float, float]], e: float) -> float:
    """log-log interpolation, clamped at the table edges."""
    if e <= table[0][0]:
        return table[0][1]
    if e >= table[-1][0]:
        return table[-1][1]
    for (e0, m0), (e1, m1) in zip(table, table[1:]):
        if e0 <= e <= e1:
            if m0 <= 0.0 or m1 <= 0.0:
                # threshold segment (pair production starts at exactly 0):
                # log-log is undefined there -> linear instead (27.12.)
                f = (e - e0) / (e1 - e0)
                return m0 + f * (m1 - m0)
            f = (math.log(e) - math.log(e0)) / (math.log(e1) - math.log(e0))
            return math.exp(math.log(m0) + f * (math.log(m1) - math.log(m0)))
    return table[-1][1]


def mu_total(mat: str, e_mev: float, rho: Optional[float] = None) -> float:
    return _interp(MU_TABLES[mat], e_mev) * (rho or RHO[mat])


def mu_photo(mat: str, e_mev: float, rho: Optional[float] = None) -> float:
    pe = _interp(PE_TABLES[mat], e_mev) * (rho or RHO[mat])
    return min(pe, mu_total(mat, e_mev, rho))


def mu_pair_g(mat: str, e_mev: float) -> float:
    """pair-production mass attenuation per gram (cm2/g); 0 below 1.022 MeV."""
    if e_mev < 1.022:
        return 0.0
    return _interp(PP_TABLES[mat], e_mev)


# --------------------------------------------------------------------------
# shielding evaluation (user 28.12.) - ANALYTIC, not Monte Carlo
# --------------------------------------------------------------------------
# The efficiency MC transports the sample->well->crystal path only; the
# castle never enters it (see the NOTE above). This section answers the
# OTHER question - "how well does the castle block the OUTSIDE world?" -
# with a simple, documented analytic model: narrow-beam exponential
# attenuation (Beer-Lambert), T = exp(-mu * x), with
#   mu(E) = (mu/rho)(E) * density      [1/cm],  x = path length [cm].
# It is NOT a transport calculation: no scattering build-up, no gaps /
# floor hole / skirt, lid included as a straight top path. Accuracy class:
# +-30 % (orientation tool, not metrology) - consistent with the tables
# above (~+-20 %). Pb/Cu values: our own compact NIST-XCOM-style anchors
# (same honesty class as the rest; see DATA_SOURCES.txt), INCLUDING the
# Pb K-edge at 88.0 keV - below the edge Pb is ~5x more transparent, which
# is exactly why the Pb K fluorescence lines (72-88 keV) escape.
# Lead shot uses the packing model above (leadshot_density); anything
# that is not "pbshot" falls back to solid lead (documented).
_MU_PB = [   # Pb total mu/rho [cm2/g], NIST-style anchors, ~+-30 %
    # below the K edge (88.0 keV): no K channel -> much more transparent
    (0.030, 27.0), (0.040, 12.5), (0.050, 6.0), (0.060, 4.0),
    (0.070, 2.45), (0.080, 1.60), (0.0879, 1.05),
    # K edge 88.0 keV: photoelectric jump (~5.5x)
    (0.0881, 5.90),
    (0.100, 5.55), (0.150, 2.59), (0.200, 1.05), (0.250, 0.55),
    (0.300, 0.300), (0.400, 0.150), (0.500, 0.110), (0.600, 0.087),
    (0.662, 0.0797), (0.800, 0.0730), (1.000, 0.0650), (1.250, 0.0588),
    (1.500, 0.0550), (2.000, 0.0480), (3.000, 0.0400)]
_MU_CU = [   # Cu total mu/rho [cm2/g], ~+-30 % (K edge 8.98 keV is far
             # below our range - no edge structure needed above 30 keV)
    (0.030, 12.0), (0.050, 2.60), (0.080, 0.90), (0.100, 0.55),
    (0.150, 0.25), (0.200, 0.17), (0.300, 0.115), (0.400, 0.095),
    (0.500, 0.085), (0.662, 0.072), (0.800, 0.066), (1.000, 0.058),
    (1.500, 0.045), (2.000, 0.040), (3.000, 0.032)]
RHO_CU = 8.96          # g/cm3


def mu_shield_pb(e_mev: float, rho_g_cm3: float) -> float:
    """linear attenuation of the castle material [1/cm]."""
    return _interp(_MU_PB, e_mev) * rho_g_cm3


def mu_cu(e_mev: float) -> float:
    """linear attenuation of a copper liner [1/cm]."""
    return _interp(_MU_CU, e_mev) * RHO_CU


def _part_density(part: dict, bb_key: str, mat_key: str) -> float:
    """effective density [g/cm3] of one shield part: lead shot -> packing
    model; anything else -> solid lead (documented fallback)."""
    mat = str(part.get(mat_key) or part.get("material") or "pbshot")
    if mat == "pbshot":
        return leadshot_density(float(part.get(bb_key) or 3.0))
    return RHO_PB


def shield_paths(geom: dict) -> Dict[str, dict]:
    """the three outside->crystal directions from the sketch: wall (side),
    floor (bottom), lid (top). Each: shield thickness [mm], shield
    density [g/cm3], copper liner thickness [mm]."""
    sh = geom.get("shield") or {}
    lid = geom.get("lid") or {}
    return {
        "wall": {"d_mm": float(sh.get("wall") or 0.0),
                 "rho": _part_density(sh, "bb_mm", "material"),
                 "cu_mm": float(sh.get("copper_mm") or 0.0)
                 if sh.get("copper") else 0.0},
        "floor": {"d_mm": float(sh.get("floor") or 0.0),
                  "rho": _part_density(sh, "floor_bb_mm", "floor_material"),
                  "cu_mm": float(sh.get("floor_copper_mm") or 0.0)
                  if sh.get("floor_copper") else 0.0},
        "lid": {"d_mm": float(lid.get("wall") or 0.0),
                "rho": _part_density(lid, "bb_mm", "material"),
                "cu_mm": float(lid.get("copper_mm") or 0.0)
                if lid.get("copper") else 0.0},
    }


def shield_transmission(geom: dict, e_mev: float) -> Dict[str, float]:
    """total transmission [0..1] per path: narrow-beam exp(-mu*x) through
    shield + copper liner. (The Al crystal casing belongs to the detector,
    not the castle - it is only added in the fluorescence report.)"""
    out: Dict[str, float] = {}
    for name, pt in shield_paths(geom).items():
        mu = 0.0
        if pt["d_mm"] > 0.0:
            mu += mu_shield_pb(e_mev, pt["rho"]) * pt["d_mm"] * 0.1
        if pt["cu_mm"] > 0.0:
            mu += mu_cu(e_mev) * pt["cu_mm"] * 0.1
        out[name] = math.exp(-mu) if mu > 0.0 else 1.0
    return out


def shield_band_table(geom: dict, band_kev: float = 300.0,
                      top_kev: float = 3000.0) -> List[Tuple[float, float,
                                                                 Dict[str, float]]]:
    """per energy band (default: 300 keV wide, 0-3000): the transmission at
    the band MIDPOINT per path. 10 bands by default. No nuclide names -
    the attribution is the analysis app's job, not this check's (user
    28.12.: the background is site-dependent)."""
    rows: List[Tuple[float, float, Dict[str, float]]] = []
    lo = 0.0
    while lo < top_kev - 1e-9:
        hi = min(top_kev, lo + band_kev)
        rows.append((lo, hi, shield_transmission(geom, 0.5 * (lo + hi) * 0.001)))
        lo = hi
    return rows


# --- Pb K fluorescence (analytic estimate, user 28.12.) -------------------
# Same four lines the analysis side already uses (hard_subtract.py,
# 18.12.: 72.80/74.97/84.94/87.24 keV). Relative intensities ~ standard.
PB_K_LINES = ((72.80, 1.00), (74.97, 0.55), (84.94, 0.12), (87.24, 0.04))
PB_K_FLUOR_YIELD = 0.96      # omega_K: P(X-ray | K vacancy) for Pb ~0.96
PB_K_INWARD_FRACTION = 0.5   # isotropic emission: half heads inward
# escape depth in Pb at 72-88 keV ~0.4 mm -> the X-rays are generated AT
# the inner surface and do not cross the castle again (documented model).


def fluorescence_report(geom: dict) -> Dict[str, object]:
    """short analytic report on the Pb K-fluorescence leaking past the
    liner (NOT MC). For each Pb K line:
        leak = omega_K * inward_fraction * T_liner(line) * T_casing(line)
    T_liner = exp(-mu_cu * d_cu) of the WALL liner (representative; floor/
    lid liners differ by <2 mm), T_casing from the exact Klein-Nishina Al
    casing attenuation. Generation needs an outside photon above the
    88.0 keV K edge interacting in the castle. Returns dict with 'lines'
    [(kev, intensity, t_liner, t_casing, leak)], 'weighted_leak',
    'verdict' ('good'/'moderate'/'weak') and 'advice'."""
    sh = geom.get("shield") or {}
    cu_mm = float(sh.get("copper_mm") or 0.0) if sh.get("copper") else 0.0
    det = geom.get("detector") or {}
    casing_mm = float(det.get("casing_mm") or 1.5)
    lines = []
    wsum = 0.0
    lsum = 0.0
    for kev, inten in PB_K_LINES:
        e = kev * 0.001
        t_liner = math.exp(-mu_cu(e) * cu_mm * 0.1) if cu_mm > 0.0 else 1.0
        # Al casing: exact Klein-Nishina attenuation per mm (no table;
        # photoelectric <few % at these energies - documented approximation)
        t_cas = math.exp(-mu_al_casing(e) * casing_mm)
        leak = PB_K_FLUOR_YIELD * PB_K_INWARD_FRACTION * t_liner * t_cas
        lines.append((kev, inten, t_liner, t_cas, leak))
        wsum += inten
        lsum += inten * leak
    weighted = lsum / wsum if wsum > 0.0 else 0.0
    if weighted < 0.10:
        verdict = "good"
    elif weighted < 0.35:
        verdict = "moderate"
    else:
        verdict = "weak"
    if verdict == "good":
        advice = ("The liner lets little of the Pb K fluorescence through.")
    elif verdict == "moderate":
        advice = ("A graded liner (Sn or Cd BETWEEN the Pb and the Cu, "
                  "K-edges 29/27 keV) would cut the leak further - their "
                  "own fluorescence is soft and caught by the Cu.")
    else:
        advice = ("The liner alone is a weak filter at 72-88 keV (its "
                  "K-edge is 9 keV). Add a Sn or Cd grading layer between "
                  "the Pb and the Cu.")
    return {"lines": lines, "weighted_leak": weighted, "verdict": verdict,
            "advice": advice, "cu_mm": cu_mm, "casing_mm": casing_mm}


# --------------------------------------------------------------------------
# Klein-Nishina
# --------------------------------------------------------------------------

R0_CM = 2.8179403e-13


def kn_total(e_mev: float) -> float:
    """total Klein-Nishina cross-section per electron (cm2)."""
    eps = e_mev / 0.511
    if eps < 1e-6:
        return 2.0 * math.pi * R0_CM ** 2
    t = 1.0 + 2.0 * eps
    return (2.0 * math.pi * R0_CM ** 2) * (
        (1.0 + eps) / (eps * eps) * (2.0 * (1.0 + eps) / t
                                     - math.log(t) / eps)
        + math.log(t) / (2.0 * eps) - (1.0 + 3.0 * eps) / (t * t))


_KN_CACHE: Dict[float, Tuple[List[float], List[float]]] = {}


def _kn_cos_table(e_mev: float, n: int = 48):
    """CDF over cos(theta) for rejection-free sampling.

    Cached per energy (0.1 keV resolution): the table used to be rebuilt
    for EVERY scatter event, which dominated the runtime (bugfix 27.12.)."""
    key = round(e_mev, 4)
    hit = _KN_CACHE.get(key)
    if hit is not None:
        return hit
    cs = [-1.0 + 2.0 * i / (n - 1) for i in range(n)]
    ws = []
    for c in cs:
        e2 = 1.0 / (1.0 + key / 0.511 * (1.0 - c))
        ws.append(e2 * e2 * (e2 + 1.0 / e2 - (1.0 - c * c)))
    cum = [0.0]
    for w in ws:
        cum.append(cum[-1] + w)
    _KN_CACHE[key] = (cs, cum)
    return cs, cum


def sample_compton(rng: random.Random, e_mev: float) -> Tuple[float, float]:
    """-> (new energy, cos(theta)) from the KN differential cross-section."""
    cs, cum = _kn_cos_table(e_mev)
    u = rng.random() * cum[-1]
    i = 0
    while cum[i + 1] < u:
        i += 1
    c = cs[i]
    e2 = 1.0 / (1.0 + e_mev / 0.511 * (1.0 - c))
    return e2, c


# --------------------------------------------------------------------------
# geometry (axisymmetric, mm) from the SIM module dict
# --------------------------------------------------------------------------

class Setup:
    def __init__(self, geom: dict, matrix_rho: float,
                 crystal_mat: str = "csi") -> None:
        det = geom["detector"]
        mar = geom["marinelli"]
        self.crystal_mat = crystal_mat
        # 27.12. (bugfix): the beaker/well material now REALLY matters -
        # densities (g/cm3) of the beaker materials; mirrors MATERIALS in
        # geometry_view.py (all low-Z organics -> "organic" tables)
        _BEAKER_RHO = {"polystyrene": 1.05, "pe": 0.94, "pla": 1.24,
                       "petg": 1.27, "pp": 0.91}
        self.beaker_rho = _BEAKER_RHO.get(str(mar.get("material", "petg")),
                                          1.05)
        self.crystal_r = det["radius"]
        self.crystal_h = det["crystal_height"]
        # 27.12. (Nutzer): aluminium casing around the crystal (tube wall,
        # mm). 0 = no casing (old setups keep working).
        self.casing_t = float(det.get("casing_mm", 0.0) or 0.0)
        self.well_r_out = mar["well_radius"]
        self.well_r_in = self.well_r_out - mar.get("well_wall", 2.0)
        self.well_bot = mar["base"] + mar["h2"]
        self.beaker_r_in = mar["outer_radius"] - mar["wall"]
        self.base = mar["base"]
        self.fill_top = mar["height"] - mar.get("headspace", 5.0)
        # 27.12. (Nutzer): a REAL Marinelli (H2 > 0) has the space UNDER
        # the well bottom filled with sample matrix - the well-bottom cap
        # (PETG) separates it from the crystal. H2 = 0 -> the well reaches
        # the beaker floor -> a plain RING (sample only around the crystal,
        # no region below). This is what makes a Marinelli a Marinelli.
        self.well_wall = float(mar.get("well_wall", 2.0))
        self.cap_z0 = self.well_bot - self.well_wall      # cap bottom z
        self.h2_region = mar["h2"] > 0 and self.cap_z0 > self.base
        # emission weight: share of the H2 region in the total sample
        _v_ann = math.pi * (self.beaker_r_in ** 2 - self.well_r_out ** 2) \
            * (self.fill_top - self.base)
        _v_h2 = (math.pi * self.well_r_out ** 2 * (self.cap_z0 - self.base)
                 if self.h2_region else 0.0)
        self.w_h2 = _v_h2 / (_v_ann + _v_h2) if (_v_ann + _v_h2) > 0 else 0.0
        self.crystal_z0 = self.well_bot + 2.0
        self.crystal_z1 = self.crystal_z0 + self.crystal_h
        self.sample_rho = matrix_rho

    def region(self, r: float, z: float) -> str:
        if r <= self.crystal_r and self.crystal_z0 <= z <= self.crystal_z1:
            return "crystal"
        # 27.12.: the aluminium casing (side wall + bottom disc) around
        # the crystal - checked AFTER the crystal so the crystal wins on
        # its own volume; the foam/tape inside the tube stays "air".
        if self.casing_t > 0.0:
            zc0 = self.crystal_z0 - self.casing_t
            if zc0 <= z < self.crystal_z0 and r <= self.crystal_r + self.casing_t:
                return "casing"                      # bottom disc
            if (self.crystal_r < r <= self.crystal_r + self.casing_t
                    and self.crystal_z0 <= z <= self.crystal_z1):
                return "casing"                      # side wall
        # 27.12. (Nutzer): real Marinelli (H2 > 0) - the well-bottom cap
        # (PETG disc; photons from below pass through it) and, under it,
        # the H2 sample region. H2 = 0 -> ring: neither exists.
        if self.h2_region:
            if r <= self.well_r_out and self.cap_z0 <= z < self.well_bot:
                return "well"            # the cap (beaker material)
            if r <= self.well_r_out and self.base <= z < self.cap_z0:
                return "sample"          # matrix under the well bottom
        if self.well_r_in <= r <= self.well_r_out and z >= self.well_bot:
            return "well"
        if self.well_r_out < r <= self.beaker_r_in and \
                self.base <= z <= self.fill_top:
            return "sample"
        return "air"

    def _mu(self, reg: str, e: float) -> Tuple[float, float, float]:
        if reg == "casing":
            # already in mm^-1 (Compton only - see mu_al_casing docs)
            m = mu_al_casing(e)
            return (m, 0.0, 0.0)
        if reg == "sample":
            mat, rho = "organic", self.sample_rho
        elif reg == "well":
            # 27.12. (bugfix): the well (beaker wall) used to be
            # transported with the CRYSTAL's tables - a 3 mm PETG wall was
            # ~15x too opaque at 100 keV and the low-energy curve was
            # pushed down. All beaker materials (PS/PE/PLA/PETG/PP) are
            # low-Z organics -> "organic" table + the material's density.
            mat, rho = "organic", self.beaker_rho
        else:
            mat, rho = self.crystal_mat, None
        # BUGFIX 27.12. (THE root cause of the "Murx"): the tables are
        # cm^-1 but the geometry is in mm - the 10x mismatch made the
        # sample ~10x too opaque and the crystal ~10x too absorptive.
        # Above 1 MeV no primary photon ever reached the crystal (every
        # one Compton-scattered in the sample first) and the curve
        # collapsed to zero. ALL values are converted to mm^-1 here, so
        # sig = tot + pp, the pe/sig and (pe+pp)/sig channel ratios and
        # the sampled step lengths are all consistent.
        k = 0.1  # cm^-1 -> mm^-1
        return (mu_total(mat, e, rho) * k, mu_photo(mat, e, rho) * k,
                mu_pair_g(mat, e) * (rho or RHO[mat]) * k)


def _cyl_hits(R: float, x: float, y: float,
              dx: float, dy: float) -> List[float]:
    a = dx * dx + dy * dy
    if a < 1e-12:
        return []
    b = 2.0 * (x * dx + y * dy)
    c = x * x + y * y - R * R
    disc = b * b - 4.0 * a * c
    if disc < 0.0:
        return []
    sq = math.sqrt(disc)
    return [(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)]


def _next_boundary(setup: Setup, x: float, y: float, z: float,
                   dx: float, dy: float, dz: float) -> float:
    best = 1e12
    radii = [setup.crystal_r, setup.well_r_in, setup.well_r_out,
             setup.beaker_r_in]
    zs = [setup.crystal_z0, setup.crystal_z1, setup.well_bot,
          setup.base, setup.fill_top]
    # 27.12.: the aluminium casing adds one radius + one z-plane
    if setup.casing_t > 0.0:
        radii.append(setup.crystal_r + setup.casing_t)
        zs.append(setup.crystal_z0 - setup.casing_t)
    # 27.12.: the well-bottom cap adds its bottom plane (H2 region)
    if setup.h2_region:
        zs.append(setup.cap_z0)
    for R in radii:
        for t in _cyl_hits(R, x, y, dx, dy):
            if 1e-6 < t < best:
                best = t
    for zz in zs:
        if abs(dz) > 1e-12:
            t = (zz - z) / dz
            if 1e-6 < t < best:
                best = t
    return best


# --------------------------------------------------------------------------
# photon MC
# --------------------------------------------------------------------------

def simulate_line(setup: Setup, e_keV: float, n_photons: int,
                  seed: int = 1, stats: Optional[dict] = None) -> float:
    """full-energy peak probability per emitted photon at e_keV."""
    rng = random.Random(seed)
    e0 = e_keV / 1000.0
    hits = 0
    if stats is not None:
        stats.setdefault("emitted", 0)
        stats.setdefault("reached_crystal", 0)
        stats.setdefault("interacted_crystal", 0)
        stats.setdefault("fe", 0)
        stats["emitted"] += n_photons
    for _ in range(n_photons):
        # --- emission point: uniform in the sample -----------------------
        # 27.12. (Nutzer): a real Marinelli (H2 > 0) also has matrix UNDER
        # the well bottom - photons are emitted from there too (short path
        # to the crystal bottom). H2 = 0 -> ring: annulus only.
        for _try in range(50):
            if setup.w_h2 > 0.0 and rng.random() < setup.w_h2:
                r = setup.well_r_out * math.sqrt(rng.random())   # disc
                z = rng.uniform(setup.base, setup.cap_z0)
            else:
                r = math.sqrt(rng.uniform(setup.well_r_out ** 2,
                                          setup.beaker_r_in ** 2))
                z = rng.uniform(setup.base, setup.fill_top)
            phi = rng.uniform(0.0, 2.0 * math.pi)
            x, y = r * math.cos(phi), r * math.sin(phi)
            # isotropic direction
            u = rng.uniform(-1.0, 1.0)
            pd = rng.uniform(0.0, 2.0 * math.pi)
            s = math.sqrt(1.0 - u * u)
            dx, dy, dz = s * math.cos(pd), s * math.sin(pd), u
            break
        # SHARED deposition state for the WHOLE history (primary + all
        # secondaries). BUGFIX 27.12.: each stack entry used to count on
        # its own, so a pair event was a "full energy" hit immediately at
        # the vertex - even when the annihilation quanta escaped.
        dep_crystal = 0.0
        dep_other = 0.0
        stack = [[x, y, z, dx, dy, dz, e0, e0]]
        while stack:
            x, y, z, dx, dy, dz, e, e0_ph = stack.pop()
            steps = 0
            while steps < 60:
                steps += 1
                rr = math.hypot(x, y)
                reg = setup.region(rr, z)
                if reg == "air":
                    # vacuum (gap ring, bore, air): just travel to the next
                    # boundary; escape only outside the beaker
                    if rr > setup.beaker_r_in:
                        break
                    bt = _next_boundary(setup, x, y, z, dx, dy, dz)
                    if bt >= 1e11:
                        break
                    x += dx * bt
                    y += dy * bt
                    z += dz * bt
                    continue
                if stats is not None and reg == "crystal":
                    stats["reached_crystal"] += 1
                tot, pe, pp = setup._mu(reg, e)   # all in mm^-1 (see _mu)
                sig = tot + pp
                if sig <= 0.0:
                    break
                bt = _next_boundary(setup, x, y, z, dx, dy, dz)
                step_i = -math.log(rng.random() + 1e-12) / sig
                # BUGFIX 27.12. (transport inversion - THE core bug): the
                # old code took t = min(step_i, bt) and ran the interaction
                # branch when t < step_i - i.e. exactly when the BOUNDARY
                # was closer than the interaction length. Photons therefore
                # never scattered inside the medium; they "interacted" at
                # every boundary they hit (and silently skipped the
                # interaction whenever step_i < bt). Above 1 MeV every
                # photon Compton-scattered at its first SAMPLE boundary,
                # lost energy there and could never reach full energy in
                # the crystal -> the curve collapsed to zero ("Kliff").
                # Correct analogue transport: interact inside the medium
                # when step_i < bt, otherwise travel to the boundary.
                if step_i < bt:
                    # interaction inside the medium at step_i
                    x += dx * step_i
                    y += dy * step_i
                    z += dz * step_i
                    u = rng.random()
                    if stats is not None and reg == "crystal":
                        stats["interacted_crystal"] += 1
                    if u < pe / sig:
                        if reg == "crystal":
                            dep_crystal += e
                        else:
                            dep_other += e
                        e = 0.0
                    elif u < (pe + pp) / sig and e > 1.022:
                        # pair production: only E - 1.022 MeV (e+/- kinetic
                        # energy) is deposited at the vertex; the two
                        # annihilation quanta travel on as separate photons
                        # (bugfix 27.12.: no full-energy credit any more).
                        dep = e - 1.022
                        if reg == "crystal":
                            dep_crystal += dep
                        else:
                            dep_other += dep
                        for _k in range(2):
                            # isotropic direction, NORMALISED (bugfix
                            # 27.12.: unnormalised vectors broke transport)
                            uu = rng.uniform(-1.0, 1.0)
                            pd2 = rng.uniform(0.0, 2.0 * math.pi)
                            s2 = math.sqrt(1.0 - uu * uu)
                            stack.append([x, y, z,
                                          s2 * math.cos(pd2),
                                          s2 * math.sin(pd2),
                                          uu, 0.511, e0_ph])
                        e = 0.0
                    else:
                        # Compton scatter
                        e_new, c = sample_compton(rng, e)
                        th = math.acos(max(-1.0, min(1.0, c)))
                        # orthonormal basis around d
                        ax = rng.uniform(-1, 1)
                        ay = rng.uniform(-1, 1)
                        az = rng.uniform(-1, 1)
                        ux = dy * az - dz * ay
                        uy = dz * ax - dx * az
                        uz = dx * ay - dy * ax
                        h = math.hypot(ux, uy, uz)
                        if h < 1e-9:
                            ux, uy, uz, h = 1.0, 0.0, 0.0, 1.0
                        ux, uy, uz = ux / h, uy / h, uz / h
                        vx = dy * uz - dz * uy
                        vy = dz * ux - dx * uz
                        vz = dx * uy - dy * ux
                        pa = rng.uniform(0.0, 2.0 * math.pi)
                        ndx = (dx * math.cos(th) + math.sin(th)
                               * (math.cos(pa) * ux + math.sin(pa) * vx))
                        ndy = (dy * math.cos(th) + math.sin(th)
                               * (math.cos(pa) * uy + math.sin(pa) * vy))
                        ndz = (dz * math.cos(th) + math.sin(th)
                               * (math.cos(pa) * uz + math.sin(pa) * vz))
                        h = math.hypot(ndx, ndy, ndz)
                        dx, dy, dz = ndx / h, ndy / h, ndz / h
                        e = e_new
                    if e <= 0.0:
                        break
                else:
                    # travel to the boundary, then re-evaluate region
                    x += dx * bt
                    y += dy * bt
                    z += dz * bt
        # after ALL secondaries are done: full energy ONLY if the whole
        # history put >= 99.9 % of e0 into the crystal and nothing outside
        if dep_crystal >= e0 * 0.999 and dep_other <= 1e-9:
            hits += 1
            if stats is not None:
                stats["fe"] += 1
    return hits / n_photons


# --------------------------------------------------------------------------
# common nuclide lines (name, E_keV, branching) for the curve driver -
# the main strong lines of the nuclides offered in the nuclide dropdown
# --------------------------------------------------------------------------

COMMON_LINES: Dict[str, List[Tuple[str, float, float]]] = {
    "Cs137": [("661.7", 661.657, 0.851)],
    "Cs134": [("604.7", 604.72, 0.976), ("795.8", 795.85, 0.855)],
    "Co60":  [("1173.2", 1173.23, 0.9985), ("1332.5", 1332.50, 0.9998)],
    "K40":   [("1460.8", 1460.78, 0.1066)],
    "Na22":  [("1274.5", 1274.53, 0.9996)],
    "Mn54":  [("834.8", 834.85, 0.9998)],
    "Zn65":  [("1115.5", 1115.52, 0.5004)],
    "Be7":   [("477.6", 477.60, 0.1044)],
    "Am241": [("59.5", 59.54, 0.359)],
    "Eu152": [("121.8", 121.78, 0.284), ("344.3", 344.28, 0.265),
              ("778.9", 778.90, 0.128), ("964.1", 964.08, 0.144)],
    "Pb214": [("351.9", 351.93, 0.352)],
    "Bi214": [("609.3", 609.31, 0.451), ("1120.3", 1120.29, 0.149),
              ("1764.5", 1764.49, 0.153)],
    "Tl208": [("583.2", 583.19, 0.303), ("2614.6", 2614.55, 0.994)],
    "Ac228": [("911.2", 911.20, 0.264)],
    "Ra226": [("186.2", 186.21, 0.035)],
    "U235":  [("185.7", 185.72, 0.572)],
}


# --------------------------------------------------------------------------
# curve driver
# --------------------------------------------------------------------------

def run_curve(geom: dict, matrix_rho: float,
              crystal_mat: str = "csi", n_photons: int = 40000, seed: int = 1,
              # 27.12. (Nutzer): 32 -> 64 grid points - the log-energy
              # grid is twice as dense now (runtime roughly doubles;
              # the loading bar shows the progress point by point)
              n_grid: int = 64, e_min: float = 30.0, e_max: float = 3000.0,
              progress: Optional[Callable] = None) -> List[dict]:
    """Efficiency curve epsilon(E) for GEOMETRY + MATRIX (30-3000 keV).

    The curve is NUCLIDE-INDEPENDENT: full-energy peak efficiency depends
    only on geometry and sample attenuation; a nuclide only reads its line
    values off this curve (see interpolate_curve) and multiplies by the
    branching ratio."""
    setup = Setup(geom, matrix_rho, crystal_mat)
    curve = []
    for i in range(n_grid):
        e = e_min * (e_max / e_min) ** (i / (n_grid - 1))
        p = simulate_line(setup, e, n_photons, seed + 100 + i)
        curve.append({"E_keV": round(e, 1), "eps_per_emitted": p})
        # 27.12. (Nutzer): progress callback for the GUI loading bar -
        # called after every energy point (runs in the worker thread:
        # NO Tk calls here, the GUI polls a plain variable)
        if progress is not None:
            try:
                progress(i + 1, n_grid)
            except Exception:
                pass
    return curve


def interpolate_curve(curve: List[dict], e_keV: float) -> float:
    """log-log interpolation of the curve at e_keV."""
    pts = [(p["E_keV"], p["eps_per_emitted"]) for p in curve
           if p.get("eps_per_emitted", 0) > 0]
    if not pts:
        return 0.0
    if e_keV <= pts[0][0]:
        return pts[0][1]
    if e_keV >= pts[-1][0]:
        return pts[-1][1]
    for (e0, m0), (e1, m1) in zip(pts, pts[1:]):
        if e0 <= e_keV <= e1:
            f = (math.log(e_keV) - math.log(e0)) / (math.log(e1) - math.log(e0))
            return math.exp(math.log(m0) + f * (math.log(m1) - math.log(m0)))
    return pts[-1][1]


def convention_filename(prefix: str, name: str, when=None) -> str:
    """29.12. (Nutzer): file-naming convention for the saved data folders.

    Result: ``<Prefix>_<name>_<YYYYMMDD_HHMMSS>.json`` - the PREFIX marks
    the folder (RefP_ = Reference Points, SynCal_ = Synthetic Calibration,
    Setup_ = Setup Files, ActR_ = Activity Results), the MIDDLE is the name
    the user typed, and the trailing stamp keeps files sortable and
    collision-free. Spaces become underscores; path separators and ':' are
    removed (macOS shows ':' as '/'); an empty name becomes 'unnamed'.
    Umlauts/ß/parentheses/hyphens/dots are kept as typed.
    """
    import datetime as _dt
    import re as _re
    when = when or _dt.datetime.now()
    stamp = when.strftime("%Y%m%d_%H%M%S")
    clean = _re.sub(r"\s+", "_", str(name or "").strip())
    clean = clean.replace("/", "_").replace("\\", "_").replace(":", "_")
    clean = clean.strip("._")
    if not clean:
        clean = "unnamed"
    return "%s_%s_%s.json" % (prefix, clean, stamp)