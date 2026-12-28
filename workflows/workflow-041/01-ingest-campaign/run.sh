#!/bin/bash
set -e
echo "Starting Node 01: ingest-campaign"
python script.py "$@"
echo "Node 01 completed"
