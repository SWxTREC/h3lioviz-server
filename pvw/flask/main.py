import logging

import get_timeseries as timeseries
import h3lioviz_list_runs as runs
import sync_metadata as metadata
from flask import Flask, abort, jsonify

app = Flask(__name__)

logger = logging.getLogger(__name__)


@app.route("/h3lioviz/metadata/health", methods=["GET"])
def health():
    return jsonify(status="ok"), 200


@app.route("/h3lioviz/metadata/ec2start", methods=["GET"])
def ec2start():
    return "Starting instance ['i-xyz123']", 200


@app.route("/h3lioviz/metadata/ec2status", methods=["GET"])
def ec2status():
    return "['i-xyz123'] running, ok", 200


@app.route("/h3lioviz/metadata/getTimeSeries/<run_id>/<satellite>", methods=["GET"])
def get_timeseries(run_id: str, satellite: str):
    try:
        payload = timeseries.get_timeseries(run_id, satellite)
    except FileNotFoundError:
        abort(404, description="Time series not found")
    except RuntimeError as exc:
        abort(500, description=str(exc))
    except Exception as e:
        logger.exception("Failed to fetch time series for run %s", run_id)
        abort(500, description=f"Failed to fetch time series: {str(e)}")
    return jsonify(payload), 200


@app.route("/h3lioviz/metadata/availableRuns", methods=["GET"])
def available_runs():
    try:
        data = runs.list_runs()
    except RuntimeError as exc:
        abort(500, description=str(exc))
    except Exception as e:
        logger.exception("Failed to list available runs")
        abort(500, description=f"Failed to list runs: {e}")
    return jsonify({"data": data, "next_token": None}), 200


@app.route("/h3lioviz/metadata/syncMetadata", methods=["GET"])
def sync_metadata():
    try:
        report = metadata.sync_metadata()
    except RuntimeError as exc:
        abort(500, description=str(exc))
    except Exception as e:
        logger.exception("Failed to sync metadata: %s", str(e))
        abort(500, description=f"Failed to sync metadata: {str(e)}")
    return jsonify(report), 200


if __name__ == "__main__":
    # Listen on all interfaces so Apache can reverse-proxy to it
    app.run(host="0.0.0.0", port=5000)
