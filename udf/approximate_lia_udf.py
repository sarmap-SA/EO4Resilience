"""
Approximate Local Incidence Angle (LIA) datacube 
generation for openEO/CDSE.

Inputs:
    - SAR geometry incidence angle
    - SAR geometry LOS azimuth
    - Ellipsoidal COP GLO-30 DEM
    - imgery crs

Output: single band datacube containing the LIA
"""
import numpy as np
import xarray as xr
from pyproj import CRS, Proj
from openeo.udf import XarrayDataCube


def horn_gradients(
    z, 
    dx, 
    dy
):
    # --------------------------------------------------
    # 3x3 Horn terrain gradient.
    # z is ordered as (y, x).
    # 
    # dx can be a scalar or a (rows, 1) array.
    # dy is a scalar in metres.
    # 
    # Derivatives follow increasing array column/row
    # directions. Map-axis signs are corrected later.
    # --------------------------------------------------

    zp = np.pad(
        z, 
        pad_width=1, 
        mode="edge"
    )

    z1 = zp[:-2, :-2]
    z2 = zp[:-2, 1:-1]
    z3 = zp[:-2, 2:]

    z4 = zp[1:-1, :-2]
    z6 = zp[1:-1, 2:]

    z7 = zp[2:, :-2]
    z8 = zp[2:, 1:-1]
    z9 = zp[2:, 2:]

    dz_dx_array = (
        (z3 + 2.0 * z6 + z9)
        - (z1 + 2.0 * z4 + z7)
    ) / (8.0 * dx)

    dz_dy_array = (
        (z7 + 2.0 * z8 + z9)
        - (z1 + 2.0 * z2 + z3)
    ) / (8.0 * dy)

    return dz_dx_array, dz_dy_array


def get_pixel_spacing(
    x, 
    y, 
    crs_input
):
    # --------------------------------------------------
    # Return pixel spacing in metres.
    # 
    # Geographic CRS:
    #     WGS84 longitude/latitude only (EPSG:4326),
    #     with row-dependent dx.
    # 
    # Projected CRS:
    #     Supports conventional east/north projected
    #     coordinates with locally small scale distortion.
    # 
    # The returned spacing values are positive.
    # --------------------------------------------------

    crs = CRS.from_user_input(crs_input)

    if len(x) < 2 or len(y) < 2:
        raise ValueError("DEM chunk too small.")

    x_diff = np.diff(x)
    y_diff = np.diff(y)

    if not np.all(np.isfinite(x_diff)):
        raise ValueError("Invalid x coordinates.")

    if not np.all(np.isfinite(y_diff)):
        raise ValueError("Invalid y coordinates.")

    if not (
        np.all(x_diff > 0) or np.all(x_diff < 0)
    ):
        raise ValueError("x coordinates are not monotonic.")

    if not (
        np.all(y_diff > 0) or np.all(y_diff < 0)
    ):
        raise ValueError("y coordinates are not monotonic.")

    dx_native = float(np.median(np.abs(x_diff)))
    dy_native = float(np.median(np.abs(y_diff)))

    if dx_native <= 0 or dy_native <= 0:
        raise ValueError(
            "Invalid pixel spacing: dx={}, dy={}".format(
                dx_native, dy_native
            )
        )
    
    # --------------------------------------------------
    # Geographic WGS84: degrees -> metres
    # --------------------------------------------------

    if crs.is_geographic:
        
        # The coordinate formulas below explicitly assume
        # x = longitude and y = latitude in degrees.
        
        if crs.to_epsg() != 4326:
            raise ValueError(
                "Geographic CRS not supported: {}. "
                "Expected EPSG:4326.".format(crs_input)
            )

        if np.any(np.abs(y) >= 90.0):
            raise ValueError("Invalid latitude values.")

        lat = np.deg2rad(y)

        dlon = np.deg2rad(dx_native)
        dlat = np.deg2rad(dy_native)

        a = 6378137.0
        e2 = 6.6943799901413165e-3

        sin_lat = np.sin(lat)
        w = 1.0 - e2 * sin_lat**2

        N = a / np.sqrt(w)

        M = a * (1.0 - e2) / (w**1.5)

        dx = (
            N * np.cos(lat) * dlon
        )[:, np.newaxis]

        dy_rows = M * dlat

        dy = dy_rows[:, np.newaxis]

        if np.any(dx <= 0) or np.any(dy <= 0):
            raise ValueError(
                "Invalid geographic pixel spacing."
            )

        return dx, dy
    
    # --------------------------------------------------
    # Projected CRS: linear units -> metres
    # --------------------------------------------------

    if crs.is_projected:

        axes = crs.axis_info

        if len(axes) < 2:
            raise ValueError(
                "Projected CRS has insufficient axis metadata."
            )

        # Horn + LOS projection assumes that x and y
        # correspond approximately to East and North.
        
        directions = [
            axis.direction.lower()
            for axis in axes[:2]
        ]

        if directions[0] not in ("east", "west"):
            raise ValueError(
                "Unsupported projected x-axis direction: {}"
                .format(directions[0])
            )

        if directions[1] not in ("north", "south"):
            raise ValueError(
                "Unsupported projected y-axis direction: {}"
                .format(directions[1])
            )

        fx = axes[0].unit_conversion_factor
        fy = axes[1].unit_conversion_factor

        if fx is None or fy is None:
            raise ValueError(
                "Missing projected CRS unit conversion."
            )

        dx = dx_native * float(fx)
        dy = dy_native * float(fy)

        try:
            proj = Proj(crs)
            from pyproj import Transformer

            transformer = Transformer.from_crs(
                crs,
                CRS.from_epsg(4326),
                always_xy=True
            )

            lon, lat = transformer.transform(
                float(np.mean(x)),
                float(np.mean(y))
            )

            factors = proj.get_factors(lon, lat)

            max_scale_error = max(
                abs(factors.meridional_scale - 1.0),
                abs(factors.parallel_scale - 1.0)
            )

            if max_scale_error > 0.01:
                raise ValueError(
                    "Projection scale distortion exceeds 1% "
                    "at chunk centre: {:.4%}. "
                    "Use a locally suitable projected CRS "
                    "or geographic EPSG:4326."
                    .format(max_scale_error)
                )

        except ValueError:
            raise
        except Exception as exc:
            raise ValueError(
                "Could not validate projection scale "
                "for {}: {}".format(crs_input, exc)
            )

        if dx <= 0 or dy <= 0:
            raise ValueError(
                "Invalid projected pixel spacing."
            )

        return dx, dy

    raise ValueError(
        "Unsupported CRS: {}".format(crs_input)
    )


def apply_datacube(
    cube: XarrayDataCube, 
    context: dict
) -> XarrayDataCube:

    cube = cube.get_array()
    
    # --------------------------------------------------
    # SAR geometry and CRS
    # --------------------------------------------------

    incidence_deg = float(context["incidence_angle"])
    alos_deg = float(context["los_azimuth"])

    if "crs" not in context:
        raise ValueError(
            "Missing 'crs' in UDF context."
        )

    crs_input = context["crs"]

    if not np.isfinite(incidence_deg):
        raise ValueError("Invalid incidence angle.")

    if not np.isfinite(alos_deg):
        raise ValueError("Invalid LOS azimuth.")

    sensor_azimuth_deg = alos_deg

    incidence = np.deg2rad(incidence_deg)
    sensor_azimuth = np.deg2rad(sensor_azimuth_deg)
    
    # --------------------------------------------------
    # Extract DEM
    # --------------------------------------------------

    if "x" not in cube.dims or "y" not in cube.dims:
        raise ValueError(
            "Expected x/y dimensions, got: {}".format(
                cube.dims
            )
        )

    dem = cube.squeeze(drop=True)

    if set(dem.dims) != {"x", "y"}:
        raise ValueError(
            "Expected only x/y after squeezing, got: {}"
            .format(dem.dims)
        )

    dem_yx = dem.transpose("y", "x")

    z = dem_yx.values.astype(np.float64)

    x = dem_yx.coords["x"].values.astype(np.float64)
    y = dem_yx.coords["y"].values.astype(np.float64)
    
    # --------------------------------------------------
    # Pixel spacing in metres
    # --------------------------------------------------

    dx, dy = get_pixel_spacing(
        x=x,
        y=y,
        crs_input=crs_input
    )
    
    # --------------------------------------------------
    # Terrain gradient
    # --------------------------------------------------

    dz_dx_array, dz_dy_array = horn_gradients(
        z=z,
        dx=dx,
        dy=dy
    )

    # Correct for actual coordinate convention.
    # Positive dz_dx = elevation increasing East.
    # Positive dz_dy = elevation increasing North.

    if x[-1] < x[0]:
        dz_dx = -dz_dx_array
    else:
        dz_dx = dz_dx_array

    if y[-1] < y[0]:
        dz_dy = -dz_dy_array
    else:
        dz_dy = dz_dy_array
    
    # --------------------------------------------------
    # Project terrain gradient into range direction
    # --------------------------------------------------

    # Azimuth convention:
    # 0 degrees = North
    # 90 degrees = East

    range_gradient = (
        dz_dx * np.sin(sensor_azimuth)
        + dz_dy * np.cos(sensor_azimuth)
    )

    alpha_range = np.arctan(range_gradient)
    
    # --------------------------------------------------
    # Signed projected Local Incidence Angle
    # --------------------------------------------------

    # Preserve signed LIA definition.
    lia = np.rad2deg(
        incidence - alpha_range
    )

    # Wrap to [-90, +90).
    lia = ((lia + 90.0) % 180.0) - 90.0

    lia = lia.astype(np.float32)

    lia[~np.isfinite(z)] = np.nan

    # --------------------------------------------------
    # Build output DataArray
    # --------------------------------------------------

    lia_da = xr.DataArray(
        lia,
        dims=("y", "x"),
        coords={
            "y": dem_yx.coords["y"],
            "x": dem_yx.coords["x"]
        },
        name="LIA"
    )

    # --------------------------------------------------
    # Restore all original non-spatial dimensions
    # --------------------------------------------------

    result = lia_da

    for dim in cube.dims:

        if dim in ("x", "y"):
            continue

        if cube.sizes[dim] != 1:
            raise ValueError(
                "Expected non-spatial dimension '{}' to "
                "have size 1, got {}".format(
                    dim,
                    cube.sizes[dim]
                )
            )

        if dim in cube.coords:
            coord_value = cube.coords[dim].values[0]
        elif dim == "bands":
            coord_value = "LIA"
        else:
            coord_value = 0

        if dim == "bands":
            coord_value = "LIA"

        result = result.expand_dims({
            dim: [coord_value]
        })

    result = result.transpose(*cube.dims)

    return XarrayDataCube(result)
