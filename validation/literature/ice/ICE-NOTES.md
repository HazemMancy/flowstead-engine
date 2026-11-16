# Ice Ih for the frost point (owner session, 2026-11-16)

Sources (free IAPWS releases, downloaded from iapws.org on 2026-11-16; cited, not stored in the repository):
- IAPWS R14-08(2011), "Revised Release on the Pressure along the Melting and Sublimation Curves of Ordinary Water
  Substance", Plzen 2011. Sublimation pressure, Eq. (6), p. 5; verification value Table 3, p. 7.
- IAPWS R10-06(2009), "Revised Release on the Equation of State 2006 for H2O Ice Ih", Doorwerth 2009. Gibbs energy
  Eq. (1) and Table 2, p. 4; check values Table 6, p. 12. Background: Wagner et al., J. Phys. Chem. Ref. Data 40
  (2011) 043103 (sublimation); Feistel and Wagner, J. Phys. Chem. Ref. Data 35 (2006) 1021 (ice EOS).

## Transcription

Sublimation pressure, R14 Eq. (6), valid 50 K to 273.16 K:
  ln(p_subl/p_t) = theta^-1 * sum_{i=1..3} a_i theta^b_i,  theta = T/T_t,  T_t = 273.16 K,  p_t = 611.657 Pa
  a = -0.212144006e2, 0.273203819e2, -0.610598130e1
  b =  0.333333333e-2, 0.120666667e1, 0.170333333e1
  Uncertainty at the triple point 0.0011 % (k = 2); larger at lower T (release Fig. 2, Eqs. 7a/7b).

Ice Gibbs energy, R10 Eq. (1), Table 2 (s0 on the IAPWS-95 basis, so ice and IAPWS-95 water share one reference):
  g(T,p) = g0(p) - s0 Tt tau + Tt Re{ sum_{k=1,2} r_k [ (t_k - tau) ln(t_k - tau) + (t_k + tau) ln(t_k + tau)
           - 2 t_k ln t_k - tau^2/t_k ] },  g0(p) = sum_{k=0..4} g0k (pi - pi0)^k,  r2(p) = sum_{k=0..2} r2k (pi - pi0)^k
  tau = T/Tt, pi = p/pt, pi0 = 101325/611.657. All constants exactly as in ice_check.py (from Table 2).
  Ice volume v = (dg/dp)_T.

## Checks (ice_check.py; CoolProp 8.0.0 for IAPWS-95, cross-check only)

1. Release verification values, reproduced to every printed digit:
   - R14 Table 3: p_subl(230 K) = 8.947353e-6 MPa (release 8.94735e-6).
   - R10 Table 6, g and v at (Tt, pt), (273.152519 K, p0), (100 K, 100 MPa): g within 4e-10 J/kg at the triple point,
     v within 1e-12 relative.
2. Independent route: p_subl from g_ice(T, p) = g_vapour(T, p), vapour from IAPWS-95 (by density and T; PropsSI
   refuses T below 273.16 K). Agrees with Eq. (6) within 0.007 % from 200 to 273 K (273.0 K -0.0004 %, 253.15 K
   +0.0037 %, 233.15 K +0.0069 %, 200 K -0.0053 %). Reference check: g_ice(Tt, pt) 0.611784 J/kg vs IAPWS-95
   saturated liquid 0.611782 J/kg.
3. Poynting factor exp(v_ice (p - p_subl)/RT) at 263.15 K: 1.0009 (0.1 MPa), 1.0090 (1 MPa), 1.0458 (5 MPa),
   1.0937 (10 MPa), 1.1960 (20 MPa). v_ice about 19.6 cm3/mol. Not negligible at pipeline pressures.

## For the engine (frost point, B2)

f_ice(T, p) = p_subl(T) * phi_sat(T) * exp( integral from p_subl to p of v_ice dp / RT ).
- phi_sat: fugacity coefficient of pure water vapour at (T, p_subl); p_subl is below 612 Pa, so phi_sat is 1 within
  about 1e-5 (not computed here; the engine should compute it from its EOS for consistency).
- v_ice from R10 (or the constant 19.6 cm3/mol with a stated error: it changes by 0.2 % from 0.1 to 20 MPa).
- Frost point: T where y_w phi_w^V p = f_ice. Liquid-water dew point stays as B1 alongside it.

Not checked: phi_sat from the engine's EOS; frost points against measured data (none here).
