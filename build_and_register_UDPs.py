try:
    import truststore
    truststore.inject_into_ssl()
except ImportError:
    pass

import argparse
import logging
import openeo

from EO4Resilience_AGB import AGBDatacube
from EO4Resilience_EBVs import EBVsDatacube
from EO4Resilience_FWS import FWSDatacube
from EO4Resilience_GF import GFDatacube
from EO4Resilience_functional_EBVs import FuncEBVsDatacube
from EO4Resilience_structural_EBVs import StructEBVsDatacube


BACKEND_URL = "https://openeo.dataspace.copernicus.eu"

PIPELINES = [
    ("eo4resilience_agb", AGBDatacube),
    ("eo4resilience_ebvs", EBVsDatacube),
    ("eo4resilience_fws", FWSDatacube),
    ("eo4resilience_gf", GFDatacube),
    ("eo4resilience_functional_ebvs", FuncEBVsDatacube),
    ("eo4resilience_structural_ebvs", StructEBVsDatacube),
]


def main(register=False):
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    # -----------------------------------------------------------
    # Connect to the openEO backend.
    # -----------------------------------------------------------

    try:
        connection = openeo.connect(
            BACKEND_URL
        ).authenticate_oidc()

    except Exception:
        logging.exception("Failed to connect to the openEO backend")
        return 1

    # -----------------------------------------------------------
    # Generate and optionally register the UDPs.
    # -----------------------------------------------------------

    successful = []
    failed = []

    for udp_id, pipeline_class in PIPELINES:
        try:
            logging.info("Processing %s", udp_id)

            pipeline = pipeline_class(connection=connection)

            if register:
                pipeline.register_udp(udp_id=udp_id)
                logging.info("Registered %s", udp_id)
            else:
                pipeline.generate_udp(udp_id=udp_id)
                logging.info("Generated %s", udp_id)

            successful.append(udp_id)

        except Exception:
            logging.exception("Failed to process %s", udp_id)
            failed.append(udp_id)

    # -----------------------------------------------------------
    # Processing summary.
    # -----------------------------------------------------------

    logging.info(
        "Completed: %d successful, %d failed",
        len(successful),
        len(failed),
    )

    for udp_id in failed:
        logging.error("Failed UDP: %s", udp_id)

    return 1 if failed else 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate and optionally register EO4Resilience UDPs."
    )

    parser.add_argument(
        "--register",
        action="store_true",
        help="Register the generated UDPs on the openEO backend.",
    )

    args = parser.parse_args()

    raise SystemExit(main(register=args.register))