#!/bin/bash

# Deploy parameters.json to remote parameter browser
# Usage: ./scripts/deploy_parameters.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"

# Load .env file
ENV_FILE="$PROJECT_ROOT/.env"
if [ -f "$ENV_FILE" ]; then
    export $(cat "$ENV_FILE" | grep -v '^#' | xargs)
else
    echo "Error: .env file not found"
    echo "Create .env with: DEPLOY_USER, DEPLOY_HOST, DEPLOY_PATH"
    exit 1
fi

# Check required variables
if [ -z "$DEPLOY_USER" ] || [ -z "$DEPLOY_HOST" ] || [ -z "$DEPLOY_PATH" ]; then
    echo "Error: Missing DEPLOY_USER, DEPLOY_HOST, or DEPLOY_PATH in .env"
    exit 1
fi

# File paths
LOCAL_JSON="$PROJECT_ROOT/parameter-browser/public/parameters.json"
REMOTE_JSON="$DEPLOY_USER@$DEPLOY_HOST:$DEPLOY_PATH/parameters.json"

# Check local file exists
if [ ! -f "$LOCAL_JSON" ]; then
    echo "Error: $LOCAL_JSON not found"
    echo "Run ./scripts/generate_parameters.sh first"
    exit 1
fi

echo "Deploying $LOCAL_JSON to $REMOTE_JSON"

# Deploy
rsync -avz --no-perms --no-owner --no-group "$LOCAL_JSON" "$REMOTE_JSON"

if [ $? -eq 0 ] || [ $? -eq 23 ]; then
    echo "Deployment successful"
else
    echo "Deployment failed"
    exit 1
fi