"""
EO4Resilience Functional EBVs: reusable openEO graph and User Defined Process.

Requires the project's existing UDF modules:
  - raoq_udf
  - fric_udf

The Hyperspectral input is the fixed EO4Resilience PRR STAC 
Collection, filtered by instrument.
"""
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

from pathlib import Path
import json
import openeo
from openeo.api.process import Parameter
from openeo.processes import (
    array_element, linear_scale_range, 
    array_create
)



class FuncEBVsDatacube:
    def __init__(
        self,
        spatial_extent: dict | None = None,
        temporal_extent: list | None = None,
        connection=None,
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
            "executor-cores": "2",
            "log_level": "info",
        }
        
        # -----------------------------------------------------------
        # UDF scripts paths.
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
            "LCC": [35.181045532, 107.07739548],
            "LMA": [0.0001000000, 0.02292417],
            "LNC": [0.134512563, 0.28763186],
            "LWC": [0.001107278, 0.02249290],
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
    ):
        # --------------------------------------------------
        # Compute the hyperspectral EBVs invoking the 
        # pre-registered eo4resilience_ebvs UDP 
        # --------------------------------------------------
        
        cube_hs = self.connection.datacube_from_process(
            process_id="eo4resilience_ebvs",
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent,
        )
        
        cube_hs.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )

        EBVs_stack = cube_hs.reduce_dimension(
            dimension="t",
            reducer="first",
        )
        
        functional_traits = ["LCC", "LMA", "LNC", "LWC"]

        functional_stack = EBVs_stack.filter_bands(
            functional_traits
        )
        
        # --------------------------------------------------
        # Normalize the traits
        # --------------------------------------------------

        EBVs_normalized = functional_stack.apply_dimension(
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
            .filter_bands(["LCC"])
            .rename_labels(
                dimension="bands",
                target=[f"Functional_RaoQ_{window_size}x{window_size}"],
            )
        )
        
        # --------------------------------------------------
        # Compute FRic using the same 5x5 window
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
            fric.filter_bands(["LCC"])
            .rename_labels(
                dimension="bands",
                target=[f"Functional_FRic_{window_size}x{window_size}"],
            )
        )
        
        # --------------------------------------------------
        # Build the output stack
        # --------------------------------------------------
        
        func_EBVs_result = raoQ_result.merge_cubes(
            fric_result
        )

        return func_EBVs_result
    

    def process(self):
        if self.spatial_extent is None:
            raise ValueError("spatial_extent is required for process()")

        if self.temporal_extent is None:
            raise ValueError("temporal_extent is required for process()")

        return self._build_process(
            spatial_extent=self.spatial_extent,
            temporal_extent=self.temporal_extent,
        )
    
    
    def generate_udp(
        self,
        udp_id="eo4resilience_functional_ebvs",
    ):
        parameters = self._parameters()
        symbolic = {p.name: p for p in parameters}

        func_ebvs_cube = self._build_process(**symbolic)

        definition = {
            "id": udp_id,
            "summary": "Functional EBVs",
            "description": (
                "Uses the EO4Resilience CHIME EBVs UDP as "
                "inputs to generate the functional Rao's Q "
                "and FRic EBVs."
            ),
            "parameters": [p.to_dict() for p in parameters],
            "process_graph": func_ebvs_cube.flat_graph(),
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
        udp_id: str = "eo4resilience_functional_ebvs",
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
        outputfile: str = "functional_ebvs.tif"
    ):
        return self.process().execute_batch(
            outputfile=outputfile,
            out_format="GTiff",
            title="EO4Resilience - Functional EBVs",
            job_options=self.job_options,
        )
