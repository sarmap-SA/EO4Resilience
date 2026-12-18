"""
EO4Resilience SAR AGB: reusable openEO graph and User Defined Process.

Requires the project's existing UDF modules:
  - approximate_lia_udf
  - wcm_udf
  - smooth_udf
  - calibration_udf

The L-Band SAR input is the fixed EO4Resilience PRR STAC Collection, filtered by instrument.
"""
try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

import openeo
from openeo.api.process import Parameter
from openeo.processes import (
    if_, not_, and_, or_, is_nan, 
    ln, run_udf, is_nodata, 
    array_element, clip
)
from openeo.metadata import (
    CubeMetadata, SpatialDimension, 
    TemporalDimension, BandDimension, Band
)
import json
import math
from pathlib import Path


PRR_URL = "https://eoresults.esa.int/stac/collections/eo4resilience_01"
DEFAULT_GEOID_URL = (
    "https://raw.githubusercontent.com/"
    "sarmap-SA/EO4Resilience/main/stac/egm2008.json"
)



class AGBDatacube:
    def __init__(
        self,
        spatial_extent: dict | None = None,
        temporal_extent: list | None = None,
        connection=None,
        chm_url=None,
        apply_lia_mask=False,
        apply_lia_calibration=True,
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
        self.wcm_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "wcm_udf.py"
        )
        self.smooth_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "smooth_3x3_udf.py"
        )
        self.calibration_udf_path = (
            Path(__file__).resolve().parent 
            / "udf" 
            / "calibration_udf.py"
        )
        
        # -----------------------------------------------------------
        # User-defined parameters.
        # -----------------------------------------------------------
        
        self.spatial_extent = spatial_extent
        self.temporal_extent = temporal_extent
        self.chm_url = chm_url
        self.apply_lia_mask = apply_lia_mask
        self.apply_lia_calibration = apply_lia_calibration
        self.incidence_angle = incidence_angle
        self.los_azimuth = los_azimuth
        self.dem_crs = dem_crs
        
        # -----------------------------------------------------------
        # Default values used in the processing.
        # -----------------------------------------------------------
        
        self.max_agb_clip = 600.0
        self.correction_attenuation = 0.5
        self.eps = 1e-6
        self.lia_min = 20.0
        self.lia_max = 70.0
        self.sigmaveg = -9.0
        self.sigmagr = -23.0
        self.bet_a = -0.001214
        self.bet_b = -0.007929
        self.aH_param = 0.545454
        self.bH_param = -23.0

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
                description="AOI as EPSG:4326 GeoJSON Polygon",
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
                "chm_url",
                schema={
                    "type": ["string", "null"],
                },
                description="Optional STAC URL of the Canopy Height Model (CHM).",
                default=None,
                optional=True,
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
                description="SAR look azimuth in degrees",
            ),
            Parameter(
                "dem_crs",
                schema={
                    "type": "string",
                },
                description="CRS of DEM coordinates, e.g. EPSG:32632",
            ),
            Parameter(
                "apply_lia_mask",
                schema={
                    "type": "boolean",
                },
                description="Apply Local Incidence Angle (LIA) masking.",
                default=False,
                optional=True,
            ),
            Parameter(
                "apply_lia_calibration",
                schema={
                    "type": "boolean",
                },
                description="Apply Local Incidence Angle (LIA) calibration.",
                default=True,
                optional=True,
            ),
        ]
    
    
    @staticmethod
    def _select_cube(
        condition, 
        accept, 
        reject,
    ):
        # -----------------------------------------------------------
        # Conditional cube handling used to handle user definable 
        # processing options.
        # -----------------------------------------------------------
        
        return reject.process(
            process_id="if",
            arguments={
                "value": condition,
                "accept": accept,
                "reject": reject,
            },
        )


    def _load_ellipsoidal_dem(
        self,
        geoid_stac_url,
        extent,
    ):
        # -----------------------------------------------------------
        # load the EGM2008 geoid and the copernicus 30 m DEM
        # convert orthometric heights to ellipsoidal.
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
        # using the ellipsoidal Copernicus GLO-30 DEM.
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
                }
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


    def _apply_smooth_3x3(
        self, 
        data_linear, 
        valid_mask,
    ):
        # -----------------------------------------------------------
        # Apply smoothing on a 3x3 window.
        # -----------------------------------------------------------
        
        vh_cube = data_linear.rename_labels(
            dimension="bands",
            target=["VH"],
        )

        mask_cube = valid_mask.rename_labels(
            dimension="bands",
            target=["valid_mask"],
        )

        combined = vh_cube.merge_cubes(
            mask_cube
        )

        filtered = combined.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.smooth_udf_path,
            ),
            size=[
                {"dimension": "x", "value": 256, "unit": "px"},
                {"dimension": "y", "value": 256, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": 1, "unit": "px"},
                {"dimension": "y", "value": 1, "unit": "px"},
            ],
        )

        return filtered.filter_bands(["VH"])

      
    def _wcm_inversion(
        self,
        sigma_db,
        chm_url
    ):
        return sigma_db.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.wcm_udf_path,
                context={
                    "bet_a": self.bet_a,
                    "bet_b": self.bet_b,
                    "sigmaveg": self.sigmaveg,
                    "sigmagr": self.sigmagr,
                    "ah_param": self.aH_param,
                    "bh_param": self.bH_param,
                    "chm_url": chm_url,
                }
            ),
            size=[
                {"dimension": "x", "value": 256, "unit": "px"},
                {"dimension": "y", "value": 256, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": 0, "unit": "px"},
                {"dimension": "y", "value": 0, "unit": "px"},
            ],
        )
    
    
    def _correct_agb(
        self,
        data,
    ):
        # -----------------------------------------------------------
        # Above Ground Biomass correction based on the 
        # Canopy Height Model values.
        # -----------------------------------------------------------
        
        agb = array_element(
            data, 
            label="AGB",
        )
        chm = array_element(
            data, 
            label="CHM",
        )
        vh = array_element(
            data, 
            label="VH_dB",
        )

        chm_idl = if_(
            value=or_(
                chm <= 0,
                is_nan(chm),
            ),
            accept=1.0,
            reject=chm,
        )

        mask_correction = and_(
            chm_idl < 18.0,
            and_(
                vh > -14.0,
                and_(
                    vh < -11.0,
                    not_(is_nan(vh)),
                ),
            ),
        )

        sh = self.aH_param * chm_idl + self.bH_param

        bt = self.bet_a * sh + self.bet_b

        ratio_h = (
            (self.sigmaveg - sh)
            / (self.sigmaveg - self.sigmagr)
        )

        corrected_agb = if_(
            value=and_(
                ratio_h > 0,
                bt != 0,
            ),
            accept=(-1.0 / bt) * ln(ratio_h),
            reject=None,
        )

        agb = if_(
            value=mask_correction,
            accept=corrected_agb,
            reject=agb,
        )

        return if_(
            value=or_(
                chm < 1.0,
                is_nan(chm),
            ),
            accept=0.0,
            reject=agb,
        )


    def _build_process(
        self,
        *,
        spatial_extent,
        temporal_extent,
        incidence_angle,
        los_azimuth,
        dem_crs,
        chm_url=None,
        apply_lia_mask=False,
        apply_lia_calibration=True,
    ):
        # -----------------------------------------------------------
        # Search, load and prepare the input datacube.
        # -----------------------------------------------------------
        
        vh_cube = self.connection.load_stac(
            url=PRR_URL,
            spatial_extent=spatial_extent,
            temporal_extent=temporal_extent,
            bands=["VH"],
            properties={"instruments": lambda value: value == ["SAR"]},
        )
        
        vh_cube.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )
        
        vh_raw = vh_cube.reduce_dimension(
            dimension="t", 
            reducer="mean",
        )
        
        vh_raw = vh_raw.rename_labels(
            dimension="bands", 
            target=["VH"],
        )
        
        vh_raw.result_node().update_arguments(
            featureflags={"retain_nodata_tiles": True}
        )
        
        valid_vh_mask = vh_raw.apply(
            lambda x: if_(
                is_nan(x),
                0,
                if_(x > 0, 1, 0)
            )
        )
        
        # --------------------------------------------------
        # Compute approximate LIA and either apply a LIA 
        # calibration to the VH file (APPLY_LIA_CALIBRATION) 
        # or mask it using the LIA file (APPLY_LIA_MASK).
        # --------------------------------------------------
        
        lia = self._compute_lia(
            vh_cube, 
            spatial_extent, 
            incidence_angle, 
            los_azimuth, 
            dem_crs,
        )

        lia = lia.resample_cube_spatial(
            target=vh_raw,
            method="near",
        )

        lia = lia.rename_labels(
            dimension="bands",
            target=["LIA"],
        )

        lia = lia.mask(
            valid_vh_mask == 0
        )

        lia_valid = lia.apply(
            lambda x: and_(not_(x.is_nan()), x >= 0)
        )
        
        lia_values = lia.apply(
            lambda x: if_(
                and_(not_(x.is_nan()), x >= 0),
                x,
                0.0,
            )
        )
        
        lia_weights = lia_valid.apply(
            lambda x: if_(x, 1.0, 0.0)
        )
        
        kernel_5x5 = [[1.0] * 5 for _ in range(5)]
        
        lia_sum = lia_values.apply_kernel(
            kernel=kernel_5x5,
            factor=1.0,
            border=0,
            replace_invalid=0,
        )
        
        lia_count = lia_weights.apply_kernel(
            kernel=kernel_5x5,
            factor=1.0,
            border=0,
            replace_invalid=0,
        )
        
        lia_mean = lia_sum / lia_count.apply(
            lambda x: if_(x > 0, x, 1.0)
        )
        
        lia_mean = lia_mean.mask(
            lia_count.apply(lambda x: x == 0)
        )

        valid_mask = (vh_raw > 0) & (lia_mean >= 0)

        cleaned_vh = vh_raw.mask(
            valid_mask == 0
        )
        
        cleaned_lia = lia_mean.mask(
            valid_mask == 0
        )

        flat_lia_mask = valid_mask & (cleaned_lia >= 30) & (cleaned_lia <= 40)
        low_lia_mask = valid_mask & (cleaned_lia >= 10) & (cleaned_lia <= 25)
        high_lia_mask = valid_mask & (cleaned_lia >= 55) & (cleaned_lia <= 70)

        full_scene_geom = spatial_extent

        flat_lia = cleaned_lia.mask(flat_lia_mask == 0).rename_labels(
            dimension="bands",
            target=["flat_lia_mean"],
        )
        
        low_lia = cleaned_lia.mask(low_lia_mask == 0).rename_labels(
            dimension="bands",
            target=["low_lia_mean"],
        )
        
        high_lia = cleaned_lia.mask(high_lia_mask == 0).rename_labels(
            dimension="bands",
            target=["high_lia_mean"],
        )
        
        flat_vh = cleaned_vh.mask(flat_lia_mask == 0).rename_labels(
            dimension="bands",
            target=["flat_vh_mean"],
        )
        
        low_vh = cleaned_vh.mask(low_lia_mask == 0).rename_labels(
            dimension="bands",
            target=["low_vh_mean"],
        )
        
        high_vh = cleaned_vh.mask(high_lia_mask == 0).rename_labels(
            dimension="bands",
            target=["high_vh_mean"],
        )

        stats_cube = flat_lia
        
        for band_cube in [
            low_lia,
            high_lia,
            flat_vh,
            low_vh,
            high_vh,
        ]:
            stats_cube = stats_cube.merge_cubes(
                band_cube
            )
        
        stats_vector = stats_cube.aggregate_spatial(
            geometries=full_scene_geom,
            reducer="mean",
        )
        
        stats_raster = stats_vector.vector_to_raster(
            target=vh_raw,
        )

        stats_raster = stats_raster.mask(
            valid_vh_mask == 0
        )

        calibration_cube = stats_raster.merge_cubes(
            vh_raw
        )

        calibration_cube = calibration_cube.merge_cubes(
            lia_mean
        )

        vh_corrected = calibration_cube.apply_neighborhood(
            process=openeo.UDF.from_file(
                self.calibration_udf_path,
                context={
                    "attenuation": self.correction_attenuation,
                },
            ),
            size=[
                {"dimension": "x", "value": 256, "unit": "px"},
                {"dimension": "y", "value": 256, "unit": "px"},
            ],
            overlap=[
                {"dimension": "x", "value": 0, "unit": "px"},
                {"dimension": "y", "value": 0, "unit": "px"},
            ],
        )

        vh_corrected = vh_corrected.rename_labels(
            dimension="bands",
            target=["VH_corrected"],
        )
        
        # --------------------------------------------------
        # Mask file according to the selected option.
        # --------------------------------------------------
        
        lia_mask = lia.apply(
            lambda x: if_(
                is_nodata(x),
                0,
                if_(
                    or_(x < self.lia_min, x > self.lia_max),
                    0,
                    1,
                ),
            )
        )

        vh_input = self._select_cube(
            condition=apply_lia_calibration,
            accept=vh_corrected,
            reject=vh_raw,
        )

        smoothing_mask = self._select_cube(
            condition=apply_lia_calibration,
            accept=valid_vh_mask,
            reject=self._select_cube(
                condition=apply_lia_mask,
                accept=lia_mask,
                reject=valid_vh_mask,
            ),
        )

        # --------------------------------------------------
        # Smooth the result.
        # --------------------------------------------------

        vh_smooth_db = self._apply_smooth_3x3(
            vh_input,
            smoothing_mask,
        )

        vh_smooth_db = vh_smooth_db.rename_labels(
            dimension="bands",
            target=["VH_dB"],
        )
         
        # --------------------------------------------------
        # Optional correction using a Canopy Height file.
        # --------------------------------------------------
        
        chm_cube = self.connection.load_stac(
            url=chm_url,
            spatial_extent=spatial_extent,
            bands=["h"],
        )
        
        if chm_cube.metadata is None:
            chm_cube.metadata = CubeMetadata(
                dimensions=[
                    SpatialDimension(
                        name="x",
                        extent=[None, None],
                    ),
                    SpatialDimension(
                        name="y",
                        extent=[None, None],
                    ),
                    TemporalDimension(
                        name="t",
                        extent=[None, None],
                    ),
                    BandDimension(
                        name="bands",
                        bands=[Band(name="h")],
                    ),
                ]
            )
        
        chm_cube = chm_cube.reduce_dimension(
            dimension="t",
            reducer="first",
        )

        chm_cube = chm_cube.resample_cube_spatial(
            target=vh_raw,
            method="bilinear",
        )

        chm_cube = chm_cube.rename_labels(
            dimension="bands",
            target=["CHM"],
        )
        
        chm_cube = chm_cube.mask(
            valid_vh_mask == 0
        )
        
        # --------------------------------------------------
        # Optional CHM input
        # --------------------------------------------------

        empty_chm = vh_raw.apply(
            lambda x: x * 0.0
        ).rename_labels(
            dimension="bands",
            target=["CHM"],
        )

        chm_input = self._select_cube(
            condition=not_(is_nodata(chm_url)),
            accept=chm_cube,
            reject=empty_chm,
        )
          
        # --------------------------------------------------
        # WCM inversion with optional CHM correction
        # --------------------------------------------------

        wcm_input = vh_smooth_db.merge_cubes(chm_input)

        agb_map = self._wcm_inversion(
            wcm_input,
            chm_url=chm_url,
        )

        agb_map = agb_map.filter_bands(
            ["VH_dB"]
        ).rename_labels(
            dimension="bands",
            target=["AGB"],
        )
        
        # --------------------------------------------------
        # Replace invalid AGB values, clip to the valid 
        # range and apply a 5x5 spatial smoothing filter.
        # --------------------------------------------------
        
        agb_map_clipped = agb_map.apply(
            lambda x: clip(
                x=if_(
                    value=is_nan(x),
                    accept=0.0,
                    reject=x,
                ),
                min=0.0,
                max=self.max_agb_clip,
            )
        )

        kernel_5x5 = [[1.0 / 25.0] * 5 for _ in range(5)]


        # border 'reflect' is reported as supported, 
        # but it fails raising the error: "integer expected"
        agb_map_filtered = agb_map_clipped.apply_kernel(
            kernel=kernel_5x5,
            factor=1.0,
            border=0,
            replace_invalid=0.0,
        )
        
        agb_map_filtered = agb_map_filtered.mask(
            valid_vh_mask == 0
        )
        
        return agb_map_filtered
    
    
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
            chm_url=self.chm_url,
            apply_lia_mask=self.apply_lia_mask,
            apply_lia_calibration=self.apply_lia_calibration,
        )
    

    def generate_udp(
        self, 
        udp_id="eo4resilience_agb", 
    ):
        parameters = self._parameters()
        symbolic = {p.name: p for p in parameters}
        cube = self._build_process(**symbolic)
        
        definition = {
            "id": udp_id,
            "summary": "EO4Resilience AGB",
            "description": (
                "Above-ground biomass estimation from L-band SAR VH "
                "backscatter using Water Cloud Model inversion, "
                "with optional local incidence angle calibration "
                "and canopy height correction."
            ),
            "parameters": [p.to_dict() for p in parameters],
            "process_graph": cube.flat_graph()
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
        udp_id="eo4resilience_agb", 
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
        outputfile="agb.tif",
    ):
        return self.process().execute_batch(
            outputfile=outputfile,
            out_format="GTiff",
            title="EO4Resilience - AGB",
            job_options=self.job_options,
        )
