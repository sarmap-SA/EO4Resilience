"""
EO4Resilience Structural EBVs: reusable openEO graph and User Defined Process.

Requires the project's existing UDF modules:
  - raoq_udf
  - fric_udf

The L-Band SAR and Hyperspectral inputs are the fixed EO4Resilience PRR STAC 
Collection, filtered by instrument.
"""
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

from pathlib import Path
import json
import math
import openeo
from openeo.api.process import Parameter
from openeo.processes import (
    array_element, linear_scale_range, 
    array_create
)


class StructEBVsDatacube:
    def __init__(
        self,
        spatial_extent: dict | None = None,
        temporal_extent: list | None = None,
        temporal_extent_sar: list | None = None,
        connection=None,
        incidence_angle: float = -9999,
        los_azimuth: float = -9999,
        dem_crs=None,
        input_COH_url=None,
        chm_url=None,
        apply_lia_mask=False,
        apply_lia_calibration=True
    ):
        if spatial_extent is not None:
            if not isinstance(spatial_extent, dict):
                raise ValueError(
                    "spatial_extent must be a GeoJSON dictionary"
                )

            if spatial_extent.get("type") != "Polygon":
                raise ValueError(
                    "spatial_extent must be a GeoJSON Polygon"
                )

            if not spatial_extent.get("coordinates"):
                raise ValueError("Missing GeoJSON coordinates")

        if (
            temporal_extent is not None 
            and len(temporal_extent) != 2
        ):
            raise ValueError(
                "temporal_extent must be [start_date, end_date]"
            )
        
        if (
            temporal_extent_sar is not None 
            and len(temporal_extent_sar) != 2
        ):
            raise ValueError(
                "temporal_extent_sar must be [start_date, end_date]"
            )
        
        if incidence_angle != -9999:
            if (
                not math.isfinite(incidence_angle) 
                or not (0 <= incidence_angle <= 90)
            ):
                raise ValueError(
                    "incidence_angle must be finite and within [0, 90] degrees"
                )

        if los_azimuth != -9999:
            if (
                not math.isfinite(los_azimuth) 
                or not (-180 <= los_azimuth <= 360)
            ):
                raise ValueError(
                    "los_azimuth must be finite and within [-180, 360] degrees"
                )
        
        # -----------------------------------------------------------
        # Initialize openEO connection, default is CDSE.
        # -----------------------------------------------------------
        
        self.connection = connection or openeo.connect(
            "https://openeo.dataspace.copernicus.eu"
        ).authenticate_oidc()
        
        # -----------------------------------------------------------
        # Default job options for the backend. Loading the 
        # Hyperspectral dataset consumes a lot of memory.
        # -----------------------------------------------------------
        
        self.job_options = {
            "executor-memory": "16g",
            "executor-memoryOverhead": "4g",
            "executor-cores": 2,
            "log_level": "info",
        }
        
        # -----------------------------------------------------------
        # UDF script paths.
        # -----------------------------------------------------------
        
        self.raoq_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "rao_q_udf_5x5.py"
        )
        
        self.fric_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "fric_udf_5x5.py"
        )
        
        # -----------------------------------------------------------
        # User-defined parameters.
        # -----------------------------------------------------------
        
        self.spatial_extent = spatial_extent
        self.temporal_extent = temporal_extent
        self.temporal_extent_sar = temporal_extent_sar
        self.incidence_angle = incidence_angle
        self.los_azimuth = los_azimuth
        self.dem_crs = dem_crs
        self.input_COH_url = input_COH_url
        self.chm_url = chm_url
        self.apply_lia_mask = apply_lia_mask
        self.apply_lia_calibration = apply_lia_calibration
    
    
    @staticmethod
    def _parameters():
        # -----------------------------------------------------------
        # UDP parameters.
        # -----------------------------------------------------------
        
        return [
            Parameter(
                "spatial_extent",
                schema={
                    "type": "object",
                    "subtype": "geojson",
                    "required": ["type", "coordinates"],
                    "properties": {
                        "type": {
                            "type": "string",
                            "enum": ["Polygon"],
                        },
                        "coordinates": {
                            "type": "array",
                        },
                    },
                },
                description="AOI GeoJSON Polygon in EPSG:4326",
            ),
            Parameter(
                "temporal_extent",
                schema={
                    "type": "array",
                    "subtype": "temporal-interval",
                    "minItems": 2,
                    "maxItems": 2,
                    "items": {
                        "type": "string",
                        "format": "date",
                    },
                },
                description="Hyperspectral observation period [start, end]",
            ),
            Parameter(
                "temporal_extent_sar",
                schema={
                    "type": "array",
                    "subtype": "temporal-interval",
                    "minItems": 2,
                    "maxItems": 2,
                    "items": {
                        "type": "string",
                        "format": "date",
                    },
                },
                description="SAR observation period [start, end]",
            ),
            Parameter(
                "input_COH_url",
                schema={
                    "type": ["string", "null"],
                },
                description="Optional STAC URL of the SAR coherence product for GF.",
                optional=True,
                default=None,
            ),
            Parameter(
                "chm_url",
                schema={
                    "type": ["string", "null"],
                },
                description="Optional STAC URL of the canopy height model for AGB.",
                optional=True,
                default=None,
            ),
            Parameter(
                "apply_lia_mask",
                schema={
                    "type": "boolean",
                },
                description="Apply Local Incidence Angle (LIA) masking to GF and AGB.",
                optional=True,
                default=False,
            ),
            Parameter(
                "apply_lia_calibration",
                schema={
                    "type": "boolean",
                },
                description="Apply Local Incidence Angle (LIA) calibration to AGB.",
                optional=True,
                default=True,
            ),
            Parameter(
                "incidence_angle",
                schema={
                    "type": "number",
                },
                description="SAR incidence angle in degrees",
            ),
            Parameter(
                "los_azimuth",
                schema={
                    "type": "number",
                },
                description="SAR azimuth in degrees",
            ),
            Parameter(
                "dem_crs",
                schema={
                    "type": "string",
                },
                description="CRS of DEM coordinates, e.g. EPSG:32632",
            ),
        ]
    
    
    def _normalize_bands(
        self, 
        data,
    ):
        # --------------------------------------------------
        # Normalize and clip the input EBVs in the range 
        # [0,1]
        # --------------------------------------------------
        
        normalization_bounds = {
            "LAI": [1.080042777, 3.39666995],
            "AGB": [29.293579521, 369.36839844],
            "GF": [0.004352932, 0.59717014],
        }
        
        bounds = list(normalization_bounds.values())
        
        normalized = []

        for i, (vmin, vmax) in enumerate(bounds):
            value = array_element(
                data=data, 
                index=i,
            )

            normalized.append(
                linear_scale_range(
                    x=value,
                    inputMin=vmin,
                    inputMax=vmax,
                    outputMin=0,
                    outputMax=1,
                )
            )

        return array_create(data=normalized)
    
    
    def _build_process(
        self,
        spatial_extent,
        temporal_extent,
        temporal_extent_sar,
        incidence_angle,
        los_azimuth,
        dem_crs,
        input_COH_url=None,
        chm_url=None,
        apply_lia_mask=False,
        apply_lia_calibration=True,
    ):
        # --------------------------------------------------
        # Compute the hyperspectral EBVs needed as input for 
        # the structural EBVs invoking the pre-registered 
        # eo4resilience_ebvs UDP 
        # --------------------------------------------------
        
        cube_hs = self.connection.datacube_from_process(
            process_id="eo4resilience_ebvs",
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent,
        )
        
        cube_hs.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )
        
        # --------------------------------------------------
        # Compute the Gap-Fraction cube needed as input for 
        # the structural EBVs invoking the pre-registered 
        # eo4resilience_gf UDP 
        # --------------------------------------------------

        cube_gf = self.connection.datacube_from_process(
            process_id="eo4resilience_gf1",
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent_sar,
            incidence_angle=incidence_angle,
            los_azimuth=los_azimuth,
            dem_crs=dem_crs,
            input_COH_url=input_COH_url,
            apply_lia_mask=apply_lia_mask,
        )
        
        # --------------------------------------------------
        # Compute the Above Ground Biomass cube needed as 
        # input for the structural EBVs invoking the 
        # pre-registered eo4resilience_agb UDP 
        # --------------------------------------------------

        cube_agb = self.connection.datacube_from_process(
            process_id="eo4resilience_agb1",
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent_sar,
            incidence_angle=incidence_angle,
            los_azimuth=los_azimuth,
            dem_crs=dem_crs,
            chm_url=chm_url,
            apply_lia_mask=apply_lia_mask,
            apply_lia_calibration=apply_lia_calibration,
        )
        
        # --------------------------------------------------
        # Harmonize the input datacubes according to the 
        # hyperspectral cube and build the structural input
        # stack
        # --------------------------------------------------
        
        cube_gf_resampled = cube_gf.resample_cube_spatial(
            target=cube_hs,
            method="bilinear",
        )

        hs_2d = cube_hs.reduce_dimension(
            dimension="t",
            reducer="first",
        )

        gf_2d = cube_gf_resampled.reduce_dimension(
            dimension="t",
            reducer="first",
        )

        cube_agb_resampled = cube_agb.resample_cube_spatial(
            target=cube_hs,
            method="bilinear",
        )

        EBVs_stack = hs_2d.merge_cubes(gf_2d).merge_cubes(cube_agb_resampled)
        
        structural_traits = ["LAI", "AGB", "GF"]

        structural_stack = EBVs_stack.filter_bands(
            structural_traits
        )
        
        # --------------------------------------------------
        # Normalize the traits
        # --------------------------------------------------

        EBVs_normalized = structural_stack.apply_dimension(
            dimension="bands",
            process=self._normalize_bands,
        )
        
        # --------------------------------------------------
        # Compute the multi-dimensional Rao's Q using a 
        # 5x5 window
        # --------------------------------------------------

        window_size = 5
        radius = window_size // 2

        raoQ = EBVs_normalized.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.raoq_udf_path
            ),
            size=[
                {"dimension": "x", "value": 128, "unit": "px"},
                {"dimension": "y", "value": 128, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": radius, "unit": "px"},
                {"dimension": "y", "value": radius, "unit": "px"},
            ],
        )

        raoQ_result = (
            raoQ
            .filter_bands(["LAI"])
            .rename_labels(
                dimension="bands",
                target=[f"Structural_RaoQ_{window_size}x{window_size}"],
            )
        )
        
        # --------------------------------------------------
        # Compute FRic using the same 5x5 window.
        # --------------------------------------------------

        fric = EBVs_normalized.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.fric_udf_path
            ),
            size=[
                {"dimension": "x", "value": 128, "unit": "px"},
                {"dimension": "y", "value": 128, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": radius, "unit": "px"},
                {"dimension": "y", "value": radius, "unit": "px"},
            ],
        )

        fric_result = (
            fric.filter_bands(["LAI"])
            .rename_labels(
                dimension="bands",
                target=[f"Structural_FRic_{window_size}x{window_size}"]
            )
        )
        
        # --------------------------------------------------
        # Build the output stack.
        # --------------------------------------------------
        
        struct_EBVs_result = raoQ_result.merge_cubes(
            fric_result
        )

        return struct_EBVs_result
    

    def process(self):
        if self.spatial_extent is None:
            raise ValueError("spatial_extent is required for process()")

        if self.temporal_extent is None:
            raise ValueError("temporal_extent is required for process()")
        
        if self.temporal_extent_sar is None:
            raise ValueError("temporal_extent_sar is required for process()")
        
        if self.incidence_angle == -9999:
            raise ValueError("incidence_angle is required for process()")

        if self.los_azimuth == -9999:
            raise ValueError("los_azimuth is required for process()")
            
        if self.dem_crs is None:
            raise ValueError("dem_crs is required for process()")

        return self._build_process(
            spatial_extent=self.spatial_extent,
            temporal_extent=self.temporal_extent,
            temporal_extent_sar=self.temporal_extent_sar,
            incidence_angle=self.incidence_angle,
            los_azimuth=self.los_azimuth,
            dem_crs=self.dem_crs,
            input_COH_url=self.input_COH_url,
            chm_url=self.chm_url,
            apply_lia_mask=self.apply_lia_mask,
            apply_lia_calibration=self.apply_lia_calibration,
        )
    
    
    def generate_udp(
        self,
        udp_id="eo4resilience_structural_ebvs",
    ):
        parameters = self._parameters()
        symbolic = {p.name: p for p in parameters}

        struct_ebvs_cube = self._build_process(**symbolic)

        definition = {
            "id": udp_id,
            "summary": "Structural EBVs",
            "description": (
                "Uses the EO4Resilience CHIME EBVs, "
                "Gap Fraction and Above Ground Biomass UDPs "
                "to generate structural Rao's Q and FRic EBVs, "
                "with optional SAR coherence weighting, "
                "canopy height correction, LIA masking "
                "and LIA calibration."
            ),
            "parameters": [p.to_dict() for p in parameters],
            "process_graph": struct_ebvs_cube.flat_graph(),
        }

        output_path = (
            Path(__file__).resolve().parent
            / "udp"
            / f"{udp_id}.json"
        )
        
        output_path.parent.mkdir(
            parents=True,
            exist_ok=True
        )
        
        output_path.write_text(
            json.dumps(definition, indent=2),
            encoding="utf-8"
        )

        return definition


    def register_udp(
        self,
        udp_id="eo4resilience_structural_ebvs",
    ):

        definition = self.generate_udp(
            udp_id=udp_id
        )

        result = self.connection.save_user_defined_process(
            user_defined_process_id=definition["id"],
            process_graph=definition["process_graph"],
            parameters=definition["parameters"],
            summary=definition["summary"],
            description=definition["description"],
        )

        return result


    def execute(
        self, 
        outputfile: str = "structural_ebvs.tif"
    ):
        return self.process().execute_batch(
            outputfile=outputfile,
            out_format="GTiff",
            title="EO4Resilience - Structural EBVs",
            job_options=self.job_options,
        )
