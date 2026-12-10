## Test Case: Forested Avalanche Path

This test case compares simulations that differ with respect to the treatment of avalanche–forest interaction – disregarded, with one-way effects only, and with two-way effects. For simplicity, Coulomb friction with a constant value $\mu = 0.4$ is assumed and entrainment is neglected, but this can easily be changed by the user.

The terrain and forest data correspond to a real avalanche path in Norway on the right-hand side of the Årset Valley (Årsetdal) in Ørsta municipality, Møre og Romsdal county. The Digital Elevation Model (DEM) in the file `dem_5m_sn1.asc` uses projection UTM 33N (EPSG: 25833). It was interpolated to 5 m resolution from an openly accessible nation-wide DEM with 10 m resolution. A release area approximating an observed event

The forest data provide the number of trees **per hectare**  (file `treantall_5m_sn1.asc`) and mean breast-height diameter **in cm** (file `bhd_5m_sn1.asc`). These data were produced by [NIBIO](https://www.nibio.no/en) (Norwegian Institute for Bioeconomy) – for more information (in Norwegian) see the [SR16 web page](https://www.nibio.no/tema/skog/kart-over-skogressurser/skogressurskart-sr16). They can be freely browsed and visualized [on a web map](https://kilden.nibio.no/?topic=arealinformasjon&bgLayer=graatone&layers=skogressurs_srrtreantall_ge8&layers_opacity=0.75&layers_visibility=true) and [downloaded](https://kartkatalog.nibio.no/api/capabilities/5de45872-f534-4e97-840e-3cfd8db04398) with a spatial resolution of 16×16 m². For use in this example, they were resampled to 5×5 m², clipped to the same extent as the DEM and converted to AAIGrid format.

Four different run configuration files in the RIF format 2026-11-30 are provided:

- `mu0.4_k0.0_bare.rcf` disregards avalanche–forest interaction.
- `mu0.4_k0.0_conc.rcf` accounts for the braking effect of the forest on the avalanche (one-way coupling).
- `mu0.4_k0.0_25MPa.rcf` and `mu0.4_k0.0_50MPa.rcf` consider both the braking effect of the forest on the avalanche and the possibility that the avalanche can destroy the forest. They differ in the assumed Modulus of Rupture (MoR) of the tree trunks. 25 MPa is a rather low value, while 50 MPa is a typical value for, e.g., beech trees.

