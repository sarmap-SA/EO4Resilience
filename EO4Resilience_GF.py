"""
EO4Resilience SAR GF: reusable openEO graph and User Defined Process.

Requires the project's existing UDF modules:
  - pm_udf
  - approximate_lia_udf
  - median_udf
  - normalize_udf
  - local_stats_udf

The L-Band SAR input is the fixed EO4Resilience PRR STAC Collection, filtered by instrument.
"""
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

import openeo
from openeo.processes import (
    if_, or_, not_, is_nan, add, 
    quantiles, absolute, is_nodata
)
from openeo.metadata import (
    CubeMetadata, SpatialDimension, 
    TemporalDimension, BandDimension, Band
)
from openeo.api.process import Parameter

import json
import math
from pathlib import Path


PRR_URL = "https://eoresults.esa.int/stac/collections/eo4resilience_01"
DEFAULT_GEOID_URL = (
    "https://raw.githubusercontent.com/"
    "sarmap-SA/EO4Resilience/main/stac/egm2008.json"
)



class GFDatacube:

    def __init__(
        self, 
        spatial_extent: dict | None = None,
        temporal_extent: list | None = None,
        connection=None,
        input_COH_url=None,
        apply_lia_mask=False,
        incidence_angle: float = -9999,
        los_azimuth: float = -9999,
        dem_crs=None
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
            "log_level": "info",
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
        self.median_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "median_udf.py"
        )
        self.normalize_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "normalize_udf.py"
        )
        self.local_stats_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "local_stats_udf.py"
        )
        
        # -----------------------------------------------------------
        # User-defined parameters.
        # -----------------------------------------------------------
        
        self.spatial_extent = spatial_extent
        self.temporal_extent = temporal_extent
        self.input_COH_url = input_COH_url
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
        self.db_closed = -14.0
        self.db_open = -18.0
    
    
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
                description="SAR observation period [start, end]",
            ),
            
            Parameter(
                "input_COH_url",
                schema={
                    "type": ["string", "null"],
                },
                description="Optional STAC URL of the SAR coherence product.",
                optional=True,
                default=None,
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
    
    
    @staticmethod
    def _select_cube(
        condition, 
        accept, 
        reject,
    ):
        # -----------------------------------------------------------
        # Conditional cube handling used to handle user-defined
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


    def debug_cube(
        self, 
        cube, 
        name,
    ):
        print(f"\n{'=' * 60}")
        print(f"DEBUG: {name}")
        print(f"{'=' * 60}")

        print("Client bands:", cube.metadata.band_names)

        for dim in cube.metadata._dimensions:
            print(
                f"Dimension: {dim.name}, "
                f"type: {dim.type}"
            )

        cube.execute_batch(
            outputfile=f"debug_{name}.tif",
            title=f"DEBUG {name}",
            job_options=self.job_options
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
    

    def _normalize_on_mask(
        self,
        index, 
        i_min, 
        i_max,
    ):
        # -----------------------------------------------------------
        # Normalize the data within a mask range. The normalization
        # factors are retrieved on the whole AOI
        # -----------------------------------------------------------
        
        cv = index.rename_labels(
            dimension="bands",
            source=["VH"],
            target=["CV"],
        )

        p10 = i_min.add_dimension(
            name="bands",
            label="P10",
            type="bands",
        )

        p90 = i_max.add_dimension(
            name="bands",
            label="P90",
            type="bands",
        )

        combined = cv.merge_cubes(
            p10
        ).merge_cubes(
            p90
        )
        
        normalized = combined.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.normalize_udf_path,
            ),
            size=[
                {"dimension": "x", "value": 128, "unit": "px"},
                {"dimension": "y", "value": 128, "unit": "px"},
            ]
        )
        
        normalized = normalized.rename_labels(
            dimension="bands",
            target=["VH"],
        )

        return normalized


    def _calc_local_stats(
        self, 
        cube, 
        size,
    ):
        # -----------------------------------------------------------
        # Retrieve local statistics: mean and standard deviation
        # -----------------------------------------------------------
        
        overlap_px = size // 2

        neighborhood_size = [
            {
                "dimension": "x",
                "value": 256,
                "unit": "px"
            },
            {
                "dimension": "y",
                "value": 256,
                "unit": "px"
            }
        ]

        neighborhood_overlap = [
            {
                "dimension": "x",
                "value": overlap_px,
                "unit": "px"
            },
            {
                "dimension": "y",
                "value": overlap_px,
                "unit": "px"
            }
        ]

        local_mean = cube.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.local_stats_udf_path,
                context={
                    "size": size,
                    "output": "mean",
                },
            ),
            size=neighborhood_size,
            overlap=neighborhood_overlap
        )

        local_std = cube.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.local_stats_udf_path,
                context={
                    "size": size,
                    "output": "std",
                },
            ),
            size=neighborhood_size,
            overlap=neighborhood_overlap
        )

        return local_mean, local_std


    def _calc_cv(
        self,
        mean, 
        std,
    ):
        # -----------------------------------------------------------
        # Compute the Coefficient of Variation (CV)
        # -----------------------------------------------------------
        
        denominator = mean.apply(
            lambda x: absolute(x) + self.eps
        )

        return std / denominator


    def _get_percentiles(
        self,
        index, 
        mask, 
        aoi
    ):
        # -----------------------------------------------------------
        # Retrieve the percentiles on the whole AOI within a mask 
        # cube
        # -----------------------------------------------------------
        
        valid = index.mask(
            mask != 1
        )

        stats = valid.aggregate_spatial(
            geometries=aoi,
            reducer=lambda data: quantiles(
                data,
                probabilities=[0.10, 0.90],
            )
        )

        stats_raster = stats.vector_to_raster(
            target=index
        )
        
        metadata = stats_raster.metadata

        new_dimensions = [
            BandDimension("bands", [
                Band("0"),
                Band("1"),
            ]) if dim.name == "bands" else dim
            for dim in index.metadata._dimensions
        ]
        
        stats_raster.metadata = metadata._clone_and_update(
            dimensions=new_dimensions
        )

        return stats_raster


    def _build_process(
        self,
        *,
        spatial_extent,
        temporal_extent,
        incidence_angle,
        los_azimuth,
        dem_crs,
        apply_lia_mask=False,
        input_COH_url=None,
        geoid_url=DEFAULT_GEOID_URL,
    ):
        # -----------------------------------------------------------
        # Search, load and prepare the input datacube
        # -----------------------------------------------------------
        
        VH_cube = self.connection.load_stac(
            PRR_URL,
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent,
            bands=["VH"],
            properties={"instruments": lambda value: value == ["SAR"]},
        ).filter_bands(["VH"])
        
        VH_cube.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )
        
        invalid_vh = VH_cube.apply(
            lambda x: is_nodata(x)
        )
        
        # --------------------------------------------------
        # Compute approximate LIA
        # --------------------------------------------------
        
        lia = self._compute_lia(
            VH_cube,
            spatial_extent,
            incidence_angle,
            los_azimuth,
            dem_crs,
            geoid_url,
        )
          
        # --------------------------------------------------
        # Load coherence and use it as mask - optional
        # 
        # Note: a coherence processor was not developed 
        # within the project scope
        # --------------------------------------------------
        
        COH_cube = self.connection.load_stac(
            url=input_COH_url,
            spatial_extent=spatial_extent,
            bands=["coherence"]
        )

        if COH_cube.metadata is None:
            COH_cube.metadata = CubeMetadata(
                dimensions=[
                    SpatialDimension(
                        name="x",
                        extent=[None, None]
                    ),
                    SpatialDimension(
                        name="y",
                        extent=[None, None]
                    ),
                    TemporalDimension(
                        name="t",
                        extent=[None, None]
                    ),
                    BandDimension(
                        name="bands",
                        bands=[Band(name="coherence")]
                    ),
                ]
            )

        COH_cube.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )

        COH_cube = COH_cube.resample_cube_spatial(
            VH_cube,
            method="bilinear",
        )

        invalid_coh = COH_cube.apply(
            lambda x: is_nodata(x)
        )

        COH_cube = COH_cube.apply(
            lambda x: if_(
                x < 0,
                0.0,
                if_(x > 1, 1.0, x)
            )
        )

        COH_cube = COH_cube.mask(
            invalid_coh
        )

        # --------------------------------------------------
        # Linear sigma0 -> dB
        # --------------------------------------------------

        VH_cube_db = VH_cube.apply(
            lambda x: 10 * (
                (x > 0).if_(
                    accept=x,
                    reject=self.eps
                )
            ).log(base=10)
        )

        VH_cube_db = VH_cube_db.mask(
            invalid_vh
        )

        # --------------------------------------------------
        # Speckle filter with Perona-Malik
        # --------------------------------------------------
        
        VH_cube_db_filtered = VH_cube_db.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.pm_udf_path,
                context={
                    "iters": 12,
                    "k": 1.8,
                    "g": 0.10,
                    "apply_clipping": False,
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
        
        # --------------------------------------------------
        # Compute multi-scale statistics
        # --------------------------------------------------

        mean3, std3 = self._calc_local_stats(
            VH_cube_db_filtered, 
            size=3,
        )
        
        mean5, std5 = self._calc_local_stats(
            VH_cube_db_filtered, 
            size=5,
        )
        
        mean7, std7 = self._calc_local_stats(
            VH_cube_db_filtered, 
            size=7,
        )

        cv3 = self._calc_cv(
            mean3, 
            std3,
        )
        
        cv5 = self._calc_cv(
            mean5, 
            std5,
        )
        
        cv7 = self._calc_cv(
            mean7, 
            std7,
        )

        fmask = VH_cube_db.apply(
            lambda x: if_(is_nan(x), 0, 1)
        )

        stats3r = self._get_percentiles(
            cv3, 
            fmask, 
            spatial_extent,
        )
        
        stats5r = self._get_percentiles(
            cv5, 
            fmask, 
            spatial_extent,
        )
        
        stats7r = self._get_percentiles(
            cv7, 
            fmask, 
            spatial_extent,
        )

        # --------------------------------------------------
        # Compute multi-scale texture
        # --------------------------------------------------

        f_text3 = self._normalize_on_mask(
            cv3, 
            stats3r.band("0"), 
            stats3r.band("1"),
        )
        
        f_text5 = self._normalize_on_mask(
            cv5, 
            stats5r.band("0"), 
            stats5r.band("1"),
        )
        
        f_text7 = self._normalize_on_mask(
            cv7, 
            stats7r.band("0"), 
            stats7r.band("1"),
        )

        f_texture_multiscale = (
            f_text3 * 0.40
            + f_text5 * 0.40
            + f_text7 * 0.20
        )

        # --------------------------------------------------
        # Normalize Gap VH radiance to [0,1]
        # --------------------------------------------------
        
        gap_radiance_unclipped = VH_cube_db_filtered.apply(
            lambda x: (
                (self.db_closed - x) /
                (self.db_closed - self.db_open)
            )
        )
        
        gap_radiance = gap_radiance_unclipped.apply(
            lambda x: x.clip(min=0, max=1)
        )
        
        # --------------------------------------------------
        # Apply weights
        # --------------------------------------------------

        weighted_radiance = gap_radiance.apply(
            lambda x: x * 0.7
        )

        weighted_texture = f_texture_multiscale.apply(
            lambda x: x * 0.3
        )

        gap_amp = weighted_radiance.merge_cubes(
            weighted_texture,
            overlap_resolver=add,
        )
        
        # --------------------------------------------------
        # Use coherence as weight if available
        # --------------------------------------------------
        
        gap_coh_sharp = COH_cube.apply(
            lambda x: x ** 3.0
        )

        weighted_gap_amp = gap_amp.apply(
            lambda x: x * 0.85
        )

        weighted_gap_coh_sharp = gap_coh_sharp.apply(
            lambda x: x * 0.15
        )

        band_a = weighted_gap_amp.rename_labels(
            dimension="bands",
            target=["signal"],
        )

        band_b = weighted_gap_coh_sharp.rename_labels(
            dimension="bands",
            target=["signal"],
        )

        gap_with_coh = band_a.merge_cubes(
            band_b,
            overlap_resolver=add,
        )

        gap_without_coh = gap_amp.rename_labels(
            dimension="bands",
            target=["signal"],
        )

        gap_final_raw = self._select_cube(
            condition=not_(is_nodata(input_COH_url)),
            accept=gap_with_coh,
            reject=gap_without_coh,
        )

        # --------------------------------------------------
        # Smooth salt and pepper with a median filter.
        # --------------------------------------------------

        gap_final_raw = gap_final_raw.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.median_udf_path,
            ),
            size=[
                {"dimension": "x", "value": 128, "unit": "px"},
                {"dimension": "y", "value": 128, "unit": "px"}
            ],
            overlap=[
                {"dimension": "x", "value": 1, "unit": "px"},
                {"dimension": "y", "value": 1, "unit": "px"}
            ]
        )

        # --------------------------------------------------
        # Mask invalid local incidence angles, if LIA is 
        # available.
        # --------------------------------------------------

        output_band = gap_final_raw.metadata.band_names[0]

        invalid_LIA = lia.apply(
            lambda x: or_(
                or_(
                    x < self.lia_min,
                    x > self.lia_max
                ),
                is_nodata(x)
            )
        ).rename_labels(
            dimension="bands",
            target=[output_band],
        )

        gap_with_lia_mask = gap_final_raw.mask(
            invalid_LIA
        )

        gap_final_raw = self._select_cube(
            condition=apply_lia_mask,
            accept=gap_with_lia_mask,
            reject=gap_final_raw,
        )
        
        # --------------------------------------------------
        # Mask invalid values
        # --------------------------------------------------

        invalid_vh = VH_cube.apply(
            lambda x: is_nodata(x)
        ).rename_labels(
            dimension="bands",
            target=[output_band],
        )

        gap_final_raw = gap_final_raw.mask(
            invalid_vh
        )
        
        gap_final_raw = gap_final_raw.rename_labels(
            dimension="bands",
            target=["GF"],
        )
        
        return gap_final_raw
    
    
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
            input_COH_url=self.input_COH_url,
        )
    

    def generate_udp(
        self,
        udp_id="eo4resilience_gf",
    ):
        parameters = self._parameters()

        symbolic = {
            p.name: p for p in parameters
        }

        cube = self._build_process(
            **symbolic
        )

        definition = {
            "id": udp_id,
            "summary": "EO4Resilience Gap Fraction (GF)",
            "description": (
                "PRR SAR VH Gap Fraction, multiscale CV "
                "P10/P90, optional LIA masking, "
                "Perona-Malik and median filtering, "
                "with optional SAR coherence weighting."
            ),
            "parameters": [
                p.to_dict() for p in parameters
            ],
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
        udp_id="eo4resilience_gf",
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
        download_dir="gf_results"
    ):
        cube = self.process()

        job = cube.create_job(
            out_format="GTiff",
            title="EO4Resilience GF",
            job_options=self.job_options
        )

        job.start_and_wait()

        job.get_results().download_files(
            download_dir
        )

        return job
