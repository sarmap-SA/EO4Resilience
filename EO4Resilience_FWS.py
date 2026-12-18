"""
EO4Resilience SAR FWS: reusable openEO graph and User Defined Process.

Requires the project's existing UDF modules:
  - pm_udf
  - approximate_lia_udf

The L-Band SAR input is the fixed EO4Resilience PRR STAC Collection, filtered by instrument.
"""
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

import json
import math
from pathlib import Path
import openeo
from openeo.processes import if_, is_nan
from openeo.api.process import Parameter

PRR_URL = "https://eoresults.esa.int/stac/collections/eo4resilience_01"
DEFAULT_GEOID_URL = (
    "https://raw.githubusercontent.com/"
    "sarmap-SA/EO4Resilience/main/stac/egm2008.json"
)



class FWSDatacube:

    def __init__(
        self, 
        spatial_extent: dict | None = None,
        temporal_extent: list | None = None,
        connection=None, 
        apply_lia_mask=False,
        incidence_angle: float = -9999,
        los_azimuth: float = -9999,
        dem_crs=None,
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
        # Default job options for the backend.
        # -----------------------------------------------------------
        
        self.job_options = {
            "executor-memory": "4g",
            "executor-memoryOverhead": "4g",
            "executor-cores": 2,
            "python-memory": "2g",
        }
        
        # -----------------------------------------------------------
        # UDF script paths.
        # -----------------------------------------------------------
        
        self.lia_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "approximate_lia_udf.py"
        )
        self.pm_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "perona_malik_udf.py"
        )
        
        # -----------------------------------------------------------
        # User-defined parameters.
        # -----------------------------------------------------------
        
        self.spatial_extent = spatial_extent
        self.temporal_extent = temporal_extent
        self.apply_lia_mask = apply_lia_mask
        self.incidence_angle = incidence_angle
        self.los_azimuth = los_azimuth
        self.dem_crs = dem_crs
        
        # -----------------------------------------------------------
        # Default values used in the processing.
        # -----------------------------------------------------------
        
        self.eps = 1e-6
        self.lia_min = 25.0
        self.lia_max = 75.0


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
                        "type": {"type": "string", "enum": ["Polygon"]},
                        "coordinates": {"type": "array"},
                    },
                },
                description="AOI as EPSG:4326 GeoJSON Polygon; used for SAR, DEM and P5/P95"
            ),
            Parameter(
                "temporal_extent", 
                schema={
                    "type": "array", "subtype": "temporal-interval",
                    "minItems": 2, "maxItems": 2,
                    "items": {"type": "string", "format": "date"},
                }, 
                description="SAR observation period [start, end]"
            ),
            Parameter(
                "apply_lia_mask",
                schema={
                    "type": "boolean",
                },
                description="Apply Local Incidence Angle (LIA) masking.",
                optional=True,
                default=False,
            ),
            Parameter(
                "incidence_angle", 
                schema={
                    "type": "number"
                },
                description="SAR incidence angle (degrees), formerly view:incidence_angle"
            ),
            Parameter(
                "los_azimuth", 
                schema={
                    "type": "number"
                },
                description="SAR look azimuth (degrees), formerly view:azimuth"
            ),
            Parameter(
                "dem_crs", 
                schema={
                    "type": "string"
                },
                description="CRS of resampled DEM x/y coordinates (e.g. EPSG:32632)"
            ),
        ]
    
    
    @staticmethod
    def _select_cube(
        condition, 
        accept, 
        reject,
    ):
        # -----------------------------------------------------------
        # Conditional cube handling used to handle user defined 
        # processing options.
        # -----------------------------------------------------------
        
        return reject.process(
            process_id="if",
            arguments={
                "value": condition,
                "accept": accept,
                "reject": reject,
            }
        )


    def _load_ellipsoidal_dem(
        self,
        geoid_stac_url,
        extent,
    ):
        # -----------------------------------------------------------
        # load the EGM2008 geoid and the Copernicus 30 m DEM
        # convert orthometric heights to ellipsoidal
        # -----------------------------------------------------------
        
        geoid = self.connection.load_stac(
            geoid_stac_url,
            spatial_extent=extent,
        )
        
        dem = self.connection.load_collection(
            "COPERNICUS_30",
            spatial_extent=extent,
        )
        
        geoid_on_dem = geoid.resample_cube_spatial(
            target=dem,
            method="bilinear",
        )
        
        def remove_time(cube):
            metadata = cube.metadata
            if metadata is None:
                return cube
            try:
                metadata.temporal_dimension
            except Exception as exc:
                from openeo.metadata import MetadataException
                if isinstance(exc, MetadataException):
                    return cube
                raise
            return cube.min_time()

        geoid_on_dem_no_time = remove_time(
            geoid_on_dem
        )
        dem_no_time = remove_time(
            dem
        )

        dem_ellipsoidal = dem_no_time + geoid_on_dem_no_time
        
        return dem_ellipsoidal.rename_labels(
            dimension="bands", 
            target=["ellipsoidal_height"],
        )
    
    
    def _compute_lia(
        self, 
        vh_cube, 
        spatial_extent, 
        incidence_angle,
        los_azimuth, 
        dem_crs, 
        geoid_url=DEFAULT_GEOID_URL,
    ):
        # -----------------------------------------------------------
        # Compute an approximate Local Incidence Angle (LIA) cube
        # using the ellipsoidal Copernicus GLO-30 DEM
        # -----------------------------------------------------------
        
        dem = self._load_ellipsoidal_dem(
            geoid_url, 
            spatial_extent,
        )
        
        dem = dem.resample_cube_spatial(
            vh_cube, 
            method="cubicspline",
        )
        
        return dem.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.lia_udf_path,
                context={
                    "incidence_angle": incidence_angle,
                    "los_azimuth": los_azimuth,
                    "crs": dem_crs,
                },
            ),
            size=[
                {"dimension": "x", "value": 256, "unit": "px"},
                {"dimension": "y", "value": 256, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": 4, "unit": "px"},
                {"dimension": "y", "value": 4, "unit": "px"},
            ],
        )


    def _build_process(
        self, 
        *, 
        spatial_extent, 
        temporal_extent,
        incidence_angle, 
        los_azimuth,
        dem_crs,
        apply_lia_mask=False,
    ):
        # -----------------------------------------------------------
        # Search, load and prepare the input datacube
        # -----------------------------------------------------------
        
        vh_cube = self.connection.load_stac(
            url=PRR_URL,
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent,
            bands=["VH"],
            properties={
                "instruments": lambda value: value == ["SAR"]
            },
        )
        
        vh_cube.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )
        
        valid_vh_mask = vh_cube.apply(
            lambda x: if_(
                is_nan(x),
                0,
                if_(x > 0, 1, 0)
            )
        )
        
        # --------------------------------------------------
        # Compute approximate LIA
        # --------------------------------------------------
        
        lia = self._compute_lia(
            vh_cube, 
            spatial_extent, 
            incidence_angle,
            los_azimuth, 
            dem_crs,
        )
        
        # --------------------------------------------------
        # Get minimum and maximum VH over the time-series
        # --------------------------------------------------

        vh_min = vh_cube.reduce_dimension(
            dimension="t", 
            reducer="min",
        )
        
        vh_max = vh_cube.reduce_dimension(
            dimension="t", 
            reducer="max",
        )
        
        valid_vh_mask_2d = valid_vh_mask.reduce_dimension(
            dimension="t",
            reducer="max",
        )

        lia = lia.mask(
            valid_vh_mask_2d == 0
        )
        
        mask_lia_fws = (lia > self.lia_min) & (lia < self.lia_max)

        vh_min_masked = vh_min.mask(
            mask_lia_fws == 0
        )

        vh_max_masked = vh_max.mask(
            mask_lia_fws == 0
        )

        vh_min = self._select_cube(
            condition=apply_lia_mask,
            accept=vh_min_masked,
            reject=vh_min,
        )

        vh_max = self._select_cube(
            condition=apply_lia_mask,
            accept=vh_max_masked,
            reject=vh_max,
        )
        
        vh_min_clean = vh_min.mask(
            vh_min.apply(
                lambda x: x.is_nan()
            )
        )
        
        vh_max_clean = vh_max.mask(
            vh_max.apply(
                lambda x: x.is_nan()
            )
        )
        
        # --------------------------------------------------
        # Linear sigma0 -> dB
        # --------------------------------------------------

        vh_db = vh_cube.apply(
            lambda x: 10 * (x > 0).if_(
                accept=x, 
                reject=self.eps
            ).log(base=10)
        )
        
        # -----------------------------------------------------------
        # Retrieve the percentiles on the whole AOI after masking 
        # to define dry and wet VH
        # -----------------------------------------------------------
        
        dry_vector = vh_min_clean.aggregate_spatial(
            geometries=spatial_extent,
            reducer=lambda data: data.quantiles(
                probabilities=[0.05]
            ),
        )
        
        wet_vector = vh_max_clean.aggregate_spatial(
            geometries=spatial_extent,
            reducer=lambda data: data.quantiles(
                probabilities=[0.95]
            ),
        )
        
        dry = dry_vector.vector_to_raster(
            target=vh_db
        )
        
        wet = wet_vector.vector_to_raster(
            target=vh_db
        )
        
        # --------------------------------------------------
        # Linear sigma0 -> dB
        # --------------------------------------------------
        
        dry_db = dry.apply(
            lambda x: 10 * (x > self.eps).if_(
                accept=x, 
                reject=self.eps
            ).log(base=10)
        )
        
        wet_db = wet.apply(
            lambda x: 10 * (x > self.eps).if_(
                accept=x, 
                reject=self.eps
            ).log(base=10)
        )
        
        # --------------------------------------------------
        # Compute FWS
        # --------------------------------------------------

        fws = (vh_db - dry_db) / (wet_db - dry_db)
        
        fws = fws.apply(
            lambda x: x.clip(
                min=0, 
                max=1,
            )
        )
        
        fws_masked = fws.mask(
            mask_lia_fws == 0
        )

        fws = self._select_cube(
            condition=apply_lia_mask,
            accept=fws_masked,
            reject=fws,
        )
        
        fws = fws.mask(
            valid_vh_mask == 0
        )
        
        # --------------------------------------------------
        # Speckle filter with Perona-Malik
        # --------------------------------------------------

        fws = fws.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.pm_udf_path,
                context={
                    "iters": 10,
                    "k": 0.10,
                    "g": 0.10,
                    "apply_clipping": True,
                },
            ),
            size=[
                {"dimension": "x", "value": 512, "unit": "px"},
                {"dimension": "y", "value": 512, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": 10, "unit": "px"},
                {"dimension": "y", "value": 10, "unit": "px"},
            ],
        )
        
        fws = fws.apply(
            lambda x: x.clip(
                min=0, 
                max=1,
            )
        )
        
        fws = fws.mask(
            valid_vh_mask == 0
        )
        
        return fws.rename_labels(
            dimension="bands", 
            target=["FWS"],
        )

    
    def process(self):
        if self.spatial_extent is None:
            raise ValueError(
                "spatial_extent is required for process()"
            )

        if self.temporal_extent is None:
            raise ValueError(
                "temporal_extent is required for process()"
            )

        if self.incidence_angle == -9999:
            raise ValueError(
                "incidence_angle is required for process()"
            )

        if self.los_azimuth == -9999:
            raise ValueError(
                "los_azimuth is required for process()"
            )

        if self.dem_crs is None:
            raise ValueError(
                "dem_crs is required for process()"
            )
        
        return self._build_process(
            spatial_extent=self.spatial_extent,
            temporal_extent=self.temporal_extent,
            incidence_angle=self.incidence_angle,
            los_azimuth=self.los_azimuth,
            dem_crs=self.dem_crs,
            apply_lia_mask=self.apply_lia_mask,
        )


    def generate_udp(
        self, 
        udp_id="eo4resilience_fws",
    ):
        parameters = self._parameters()
        symbolic = {p.name: p for p in parameters}
        cube = self._build_process(**symbolic)
        
        definition = {
            "id": udp_id,
            "summary": "EO4Resilience FWS",
            "description": (
                "SAR L-band VH fractional water saturation "
                "with optional Local Incidence Angle (LIA) masking."
            ),
            "parameters": [p.to_dict() for p in parameters],
            "process_graph": cube.flat_graph(),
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
        udp_id="eo4resilience_fws",
    ):  
        definition = self.generate_udp(
            udp_id=udp_id
        )
        
        return self.connection.save_user_defined_process(
            user_defined_process_id=definition["id"],
            process_graph=definition["process_graph"],
            parameters=definition["parameters"],
            summary=definition["summary"],
            description=definition["description"],
        )


    def execute(
        self,
        download_dir="fws_results"
    ):
        cube = self.process()

        job = cube.create_job(
            out_format="GTiff",
            title="EO4Resilience FWS",
            job_options=self.job_options
        )

        job.start_and_wait()

        job.get_results().download_files(
            download_dir
        )

        return job
