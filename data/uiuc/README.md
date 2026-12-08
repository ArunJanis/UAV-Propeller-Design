# UIUC propeller data

Blade geometry and wind-tunnel measurements of two APC Thin Electric
propellers, copied unchanged from the UIUC Propeller Data Site, Volume 1:

    J. B. Brandt, R. W. Deters, G. K. Ananda, O. D. Dantsker and M. S. Selig,
    UIUC Propeller Database, Vols 1-4, University of Illinois at Urbana-Champaign,
    Department of Aerospace Engineering. https://m-selig.ae.illinois.edu/props/propDB.html

    J. B. Brandt and M. S. Selig, "Propeller performance data at low Reynolds
    numbers", AIAA Paper 2011-1255, 49th AIAA Aerospace Sciences Meeting, 2011.

| File | Content |
|---|---|
| `apce_10x7_geom.txt`, `apce_9x6_geom.txt` | r/R, c/R, pitch angle [deg] |
| `apce_10x7_pg08xx_<rpm>.txt`, `apce_9x6_rd09xx_<rpm>.txt` | J, CT, CP, efficiency at constant rpm |
| `apce_*_static_*.txt` | rpm, CT, CP at zero airspeed |

Each performance file was checked for internal consistency (efficiency equal
to J CT / CP within the rounding of the published four-digit coefficients).
