python ./llm-workflows/scripts/create_batch.py ./llm-workflows/batch_jobs/red_parameters_pdac.csv

python ./llm-workflows/scripts/upload_batch.py ./llm-workflows/batch_jobs/batch_requests.jsonl

python ./llm-workflows/scripts/batch_monitor.py batch_{} --download

python ./llm-workflows/scripts/unpack_results.py ./llm-workflows/batch_jobs/batch_{}_results.jsonl

./scripts/generate_parameters.sh --review

# Create batch requests for missing pooling metadata
python llm-workflows/scripts/create_pooling_metadata_batch.py

# Upload and monitor batch (using existing scripts)  
python llm-workflows/scripts/upload_batch.py
llm-workflows/batch_jobs/pooling_metadata_requests.jsonl
python llm-workflows/scripts/batch_monitor.py batch_12345 --download

# Unpack results (using existing script)
python llm-workflows/scripts/unpack_results.py
llm-workflows/batch_jobs/batch_12345_results.jsonl
