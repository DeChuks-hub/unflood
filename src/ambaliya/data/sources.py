"""The static data sets for the Lokoja case, as approved by the user on 15 Nov 2026.

Sizes come from HEAD requests made on 15 Nov 2026. See docs/DATA.md for licences and citations.
"""

from __future__ import annotations

from ambaliya.data.download import Source

_GLO30 = "https://copernicus-dem-30m.s3.amazonaws.com/{name}/{name}.tif"


def _glo30(lat: int, lon: int, size: int) -> Source:
    name = f"Copernicus_DSM_COG_10_N{lat:02d}_00_E{lon:03d}_00_DEM"
    return Source(
        key=f"glo30_N{lat:02d}E{lon:03d}",
        url=_GLO30.format(name=name),
        dest=f"glo30/{name}.tif",
        size=size,
        licence="Copernicus DEM licence (free, with attribution)",
        note="Copernicus DEM GLO-30, 1x1 degree tile, AWS Open Data",
    )


STATIC_SOURCES: list[Source] = [
    _glo30(7, 6, 45_866_050),
    _glo30(8, 6, 46_396_328),
    _glo30(7, 7, 45_466_626),
    _glo30(8, 7, 44_989_586),
    Source(
        key="worldcover_2021_N06E006",
        url=(
            "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
            "ESA_WorldCover_10m_2021_v200_N06E006_Map.tif"
        ),
        dest="worldcover/ESA_WorldCover_10m_2021_v200_N06E006_Map.tif",
        size=163_661_071,
        licence="CC BY 4.0",
        note="ESA WorldCover 10 m 2021 v200, 3x3 degree tile",
    ),
    Source(
        key="gsw_occurrence_0E_10N",
        url=(
            "https://storage.googleapis.com/global-surface-water/downloads2021/occurrence/"
            "occurrence_0E_10Nv1_4_2021.tif"
        ),
        dest="gsw/occurrence_0E_10Nv1_4_2021.tif",
        size=37_646_918,
        licence="Copernicus programme terms (JRC Global Surface Water; free with attribution)",
        note="JRC Global Surface Water v1.4 (1984-2021) occurrence, 10x10 degree tile",
    ),
    Source(
        key="gsw_v1_5_occurrence_0E_10N",
        url=(
            "https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/download2024/"
            "Aggregated/VER1-5/occurrence/occurrence_0E_10N_v1_5_2024.tif"
        ),
        dest="gsw/occurrence_0E_10N_v1_5_2024.tif",
        size=46_388_601,
        licence="Copernicus programme terms (JRC Global Surface Water; free of charge, credit "
        "'Source: EC JRC/Google' and cite Pekel et al. 2016)",
        note="JRC Global Surface Water v1.5 (1984-2024) occurrence, 10x10 degree tile; replaces "
        "the deprecated v1.4, whose occurrence layer JRC says introduced errors",
    ),
    Source(
        key="worldpop_nga_2020_constrained",
        url=(
            "https://data.worldpop.org/GIS/Population/Global_2000_2020_Constrained/2020/"
            "maxar_v1/NGA/nga_ppp_2020_constrained.tif"
        ),
        dest="worldpop/nga_ppp_2020_constrained.tif",
        size=52_433_902,
        licence="CC BY 4.0 (WorldPop; Bondarenko et al. 2020, doi:10.5258/SOTON/WP00682)",
        note="WorldPop 2020 population counts for Nigeria, constrained to building footprints, "
        "about 100 m",
    ),
    Source(
        key="fabdem_N00E000-N10E010",
        url=(
            "https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn/"
            "N00E000-N10E010_FABDEM_V1-2.zip"
        ),
        dest="fabdem/N00E000-N10E010_FABDEM_V1-2.zip",
        size=1_146_164_795,
        licence="CC BY-NC-SA 4.0 (non-commercial)",
        note="FABDEM v1-2 (Hawker et al. 2022), 10x10 degree block of 1x1 degree tiles",
    ),
]
