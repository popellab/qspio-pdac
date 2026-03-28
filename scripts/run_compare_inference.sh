#!/bin/bash
cd "$(dirname "$0")/.."
.venv/bin/python -c "
from maple.mcp_server import compare_inference
print(compare_inference(
    priors_csv='parameters/pdac_priors.csv',
    submodel_dir='calibration_targets/submodel_targets',
    num_samples=4000,
))
  "
