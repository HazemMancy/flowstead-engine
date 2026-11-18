# HYSYS R15 (received 2026-11-18, batch 3)

Aspen HYSYS V15, Peng-Robinson as in R11/R13, exported by the owner from their licensed HYSYS. Test references only,
never engine constants or engine data (docs/DECISIONS.md D25). Recorded in D119; request in docs/HYSYS_REQUESTS.md R15.
Case V049 (`validation/tools/make_cases_m4.py`).

- Source: `R15.zip`, 1,880,748 bytes, SHA-256 `fd0f4eb841a04e93f8a556f6c18c534f9f885ddcab9422f97d2a08ad5822f119`
  (outside the repository). `raw/` holds its 19 PNG screenshots unzipped and unedited, byte for byte
  (`.gitattributes`: `-text`). Do not edit.
- Fluid package (`Screenshot ... 192945` set-up, `192953` binary coefficients): Peng-Robinson, options HYSYS,
  enthalpy Property Package EOS, density COSTALD, Modify Tc/Pc for H2/He, Cubic EOS Analytical, phase
  identification Default; HYSYS default k_ij, "Estimate HC-HC / Set Non HC-HC to 0.0".
- Route: mixer (dry gas 100 kgmole/h + water 10 kgmole/h) + separator; SatGas = separator vapour. The mixer is
  adiabatic, so SatGas is not at 25 C. States: gas a 1000 kPa (22.381 C), gas a 7000 kPa (24.5587335 C), gas s 1000
  kPa (22.3517764 C), gas s 7000 kPa (24.5273838 C). Per state: Conditions, Properties (Water Content[Gas] and its
  unit tooltip), Composition (all 7 components, vapour and aqueous).

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/Screenshot 2026-11-18 192945.png` | 55392 | `82e2ab7235bad1065869b401d8abd507ad00146e2b4263278f41c874c239cc3d` |
| `raw/Screenshot 2026-11-18 192953.png` | 51068 | `4e573eb8dca638992c5406b303795d684e30b9b32488b482250e215f985a6144` |
| `raw/gas-a-1000kpa (2).png` | 63399 | `e433444aa4218192fad1fff531d9327e6e5a12a1e36c18c1a88d6c2ecf9498e5` |
| `raw/gas-a-1000kpa (3).png` | 149210 | `2c0de118beb3935f1d28fda15087c3a9308afb9abce7b8f80504193dc51c7d8f` |
| `raw/gas-a-1000kpa (4).png` | 80975 | `f293fde52a9491d0200335944f43023d008f423b91873fc18a24d736642ed0e7` |
| `raw/gas-a-1000kpa.png` | 162577 | `c750c4dfaa80bdf713ac595b04a0778d3f676c7cd50f96a57d2dfde61a3f216d` |
| `raw/gas-a-7000kpa (2).png` | 175487 | `3d255c6f3f8294d293594f3aab3d68b60d807c1d51a68eb302e277ca858bff08` |
| `raw/gas-a-7000kpa (3).png` | 152465 | `d2e6c8140ed0cdc072a0eef92e335ae7bbfb71b3a52ae713bf4eccc721e9c5c2` |
| `raw/gas-a-7000kpa (4).png` | 155267 | `54854a45ffc9f2746058e7c83878ff4cc844760e7a759e696ddd179303cbb679` |
| `raw/gas-a-7000kpa (5).png` | 79420 | `836a615950b37f5b4309c5a239a580860616847a837d72f533f431f04507a9c0` |
| `raw/gas-a-7000kpa.png` | 61696 | `909e98a7e0f5af4d7e2181f1c727be3b21aa5e9c4e684eecc3d0d9ed11948f1c` |
| `raw/gas-s-1000kpa (2).png` | 168046 | `bb8f913c48ade71ca85410b86cd7845a829de162ad0269ba6b7ebae96601993c` |
| `raw/gas-s-1000kpa (3).png` | 148551 | `3cc2abc9a5a65e91463ac9a18e5c3e4030cdf95f1edd060aad3dcf4e0466d15c` |
| `raw/gas-s-1000kpa (4).png` | 82206 | `f1ca6f2e512cfcb93d8d4d5b1488f08e595f4589128314fcbcc17636c47c325f` |
| `raw/gas-s-1000kpa.png` | 64202 | `2c0bd1fe07918f0846aa2e26befcab9c3488236d8ff183f82a59556e073ef37d` |
| `raw/gas-s-7000kpa (2).png` | 160348 | `21b458458e9fb652ab9e9d57841c1ea281b0fd44ab486bc1d993eabe66d760cc` |
| `raw/gas-s-7000kpa (3).png` | 148079 | `ef050423a2eddc09ca6a50bc027273a87e1604642a2da79f3bbbcbbb0006bd05` |
| `raw/gas-s-7000kpa (4).png` | 77881 | `ee32e498f74b23088550153db49d1775103088886cfe58c98e6272a77294308a` |
| `raw/gas-s-7000kpa.png` | 66312 | `ec91d09f68a520b9a1127e21a054ba5a153c72a685d6370c4a97f6658c145b1b` |
