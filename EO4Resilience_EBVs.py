"""
EO4Resilience Hyperspectral EBVs: reusable openEO graph and User Defined Process.

Requires the project's existing UDF module:
  - five_traits_udf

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

PRR_URL = "https://eoresults.esa.int/stac/collections/eo4resilience_01"

TRAITS = ("LAI", "LCC", "LNC", "LWC", "LMA")



class EBVsDatacube:
    def __init__(
        self,
        spatial_extent: dict | None = None,
        temporal_extent: list | None = None,
        connection=None,
        input_scale: float = 1.0,
        traits=TRAITS,
        batch_size: int = 4096,
        nodata=None,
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
        
        if not (0 < float(input_scale) < float('inf')):
            raise ValueError("input_scale must be finite and positive")
        
        traits = tuple(traits)
        if (
            not traits
            or len(set(traits)) != len(traits)
            or any(t not in TRAITS for t in traits)
        ):
            raise ValueError("Invalid or duplicate traits")
        
        if (
            not isinstance(batch_size, int) 
            or batch_size < 1
        ):   
            raise ValueError("batch_size must be a positive integer")
        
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
        # UDF script paths.
        # -----------------------------------------------------------
        
        self.udf_path = (
            Path(__file__).resolve().parent
            / "udf"
            / "five_traits_udf.py"
        )
        
        # -----------------------------------------------------------
        # User-defined parameters.
        # -----------------------------------------------------------
        
        self.spatial_extent = spatial_extent
        self.temporal_extent = temporal_extent
        
        # -----------------------------------------------------------
        # Default values used in the processing.
        # -----------------------------------------------------------
        
        self.config = {
            "traits": list(traits),
            "input_scale": float(input_scale),
            "batch_size": batch_size,
            "nodata": nodata,
        }
    
    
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
    

    def _load_udf_source(self) -> str:
        # --------------------------------------------------
        # Load the UDF source containing the 
        # hyperparameters.
        # --------------------------------------------------
        
        source = self.udf_path.read_text(encoding="utf-8")
        
        token = "EMBEDDED_CONTEXT = {}"
        if source.count(token) != 1:
            raise ValueError("Expected exactly one EMBEDDED_CONTEXT placeholder")
        
        return source.replace(token, "EMBEDDED_CONTEXT = " + repr(self.config), 1)
    
    
    def _build_process(
        self, 
        spatial_extent, 
        temporal_extent,
    ):
        # -----------------------------------------------------------
        # Search and load the input hyperspectral datacube.
        # -----------------------------------------------------------

        cube = self.connection.load_stac(
            url=PRR_URL,
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent,
            properties={
                "instruments": lambda value: value == ["hyperspectral_imager"]
            },
        )

        cube.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )
        
        # -----------------------------------------------------------
        #Apply the pre-trained models to the cube.
        # -----------------------------------------------------------
        
        traits_cube = cube.apply_dimension(
            dimension="bands",
            process=openeo.UDF(
                code=self._load_udf_source(),
                runtime="Python",
            ),
        )
        
        # -----------------------------------------------------------
        # Rename the output bands.
        # -----------------------------------------------------------

        traits_cube = traits_cube.rename_labels(
            dimension="bands",
            target=list(self.config["traits"]),
        )

        return traits_cube
    

    def process(self):
        if self.spatial_extent is None:
            raise ValueError(
                "spatial_extent is required for process()"
            )

        if self.temporal_extent is None:
            raise ValueError(
                "temporal_extent is required for process()"
            )

        return self._build_process(
            spatial_extent=self.spatial_extent,
            temporal_extent=self.temporal_extent,
        )
    
    
    def generate_udp(
        self,
        udp_id="eo4resilience_ebvs",
    ):
        parameters = self._parameters()
        symbolic = {p.name: p for p in parameters}

        traits_cube = self._build_process(**symbolic)

        definition = {
            "id": udp_id,
            "summary": "CHIME vegetation traits",
            "description": (
                "Loads hyperspectral data from the EO4Resilience "
                "STAC Collection and estimates vegetation traits "
                "using pre-trained ARTMO models."
            ),
            "parameters": [p.to_dict() for p in parameters],
            "process_graph": traits_cube.flat_graph(),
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
        udp_id: "eo4resilience_ebvs",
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
        outputfile="vegetation_traits.tif"
    ):
        return self.process().execute_batch(
            outputfile=outputfile,
            out_format="GTiff",
            title="EO4Resilience - Vegetation Traits",
            job_options=self.job_options,
        )
