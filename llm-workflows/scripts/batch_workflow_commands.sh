python ./llm-workflows/scripts/create_batch.py ./llm-workflows/batch_jobs/red_parameters_pdac.csv

python ./llm-workflows/scripts/upload_batch.py ./llm-workflows/batch_jobs/batch_requests.jsonl

python ./llm-workflows/scripts/batch_monitor.py batch_{} --download

python ./llm-workflows/scripts/unpack_results.py ./llm-workflows/batch_jobs/batch_{}_results.jsonl

./scripts/generate_parameters.sh --review
