#!/usr/bin/env python3
"""
Node 03: Boltz-2 structure prediction.

Wraps the `boltz predict` CLI, collects output PDB files and
confidence metrics (pLDDT, pTM, ipTM, PAE, PDE) into a
boltz_summary.json for use by the visualization node.
"""

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


# ── Prediction ────────────────────────────────────────────────────────────────

# boltz 2.2.1 defaults --msa_server_url to this address; stated explicitly so an
# image rebuild cannot silently change where sequences go. Declared in job.toml.
MSA_SERVER_URL = "https://api.colabfold.com"


def run_boltz_predict(input_file, output_dir, diffusion_samples, recycling_steps, use_msa_server):
    """Run the boltz predict CLI command."""
    cmd = [
        "boltz", "predict", input_file,
        "--output_format", "pdb",
        "--diffusion_samples", str(diffusion_samples),
        "--recycling_steps",   str(recycling_steps),
        "--devices",           "1",
        "--accelerator",       "gpu",
        "--no_kernels",
    ]

    if str(use_msa_server).lower() == "true":
        cmd.append("--use_msa_server")
        # Pin the destination here rather than inherit boltz's default,
        # so what leaves the machine is visible in this repo.
        cmd += ["--msa_server_url", MSA_SERVER_URL]

    print(f"\nRunning: {' '.join(cmd)}\n")
    result = subprocess.run(cmd, capture_output=False, text=True)

    if result.returncode != 0:
        print(f"Error: Boltz-2 failed with return code {result.returncode}")
        sys.exit(1)


# ── Output collection ─────────────────────────────────────────────────────────

def collect_outputs(input_file, output_dir):
    """Collect PDB and confidence JSON files from Boltz output directories."""
    input_basename = Path(input_file).stem

    # Boltz writes to boltz_results_<name>/predictions/<name>/
    search_patterns = [
        f"boltz_results_{input_basename}/predictions/{input_basename}/*",
        f"boltz_results_{input_basename}/*",
    ]

    collected = []
    for pattern in search_patterns:
        for filepath in glob.glob(pattern):
            if os.path.isfile(filepath):
                dest = os.path.join(output_dir, os.path.basename(filepath))
                shutil.copy2(filepath, dest)
                collected.append(os.path.basename(filepath))
                print(f"  Collected: {os.path.basename(filepath)}")

    # Fallback: walk any predictions/ subdirectory
    if not collected:
        for dirpath, _, filenames in os.walk('.'):
            if os.path.basename(dirpath) == 'predictions':
                for f in filenames:
                    src = os.path.join(dirpath, f)
                    dest = os.path.join(output_dir, f)
                    shutil.copy2(src, dest)
                    collected.append(f)
                    print(f"  Collected (fallback): {f}")

    # Clean up intermediate Boltz result directories
    for d in glob.glob("boltz_results_*"):
        if os.path.isdir(d):
            shutil.rmtree(d)
            print(f"  Cleaned up: {d}")

    return collected


# ── Confidence parsing ────────────────────────────────────────────────────────

def parse_confidence_files(output_dir):
    """Extract pLDDT, pTM, ipTM, PAE, PDE from Boltz confidence JSONs and NPZ files.

    Boltz confidence JSON fields:
      complex_plddt: mean per-complex pLDDT (0-1)
      ptm, iptm: TM-score metrics (0-1)
      complex_pde: mean PDE over complex (Å)
    PAE is in a separate pae_<name>.npz file (matrix → take mean).
    """
    import numpy as np

    confidence_files = glob.glob(os.path.join(output_dir, "confidence_*.json"))
    metrics = []

    for cf in sorted(confidence_files):
        with open(cf, 'r') as f:
            data = json.load(f)

        stem = Path(cf).stem  # confidence_boltz_input_model_0
        sample_name = stem.replace('confidence_', '', 1)

        entry = {
            'sample': sample_name,
            'plddt':  data.get('complex_plddt', None),
            'ptm':    data.get('ptm',           None),
            'iptm':   data.get('iptm',          None),
            'pde_mean': round(data['complex_pde'], 4) if 'complex_pde' in data else None,
        }

        # PAE is in pae_<sample_name>.npz (residue×residue matrix)
        pae_path = os.path.join(output_dir, f"pae_{sample_name}.npz")
        if os.path.exists(pae_path):
            pae_data = np.load(pae_path)
            key = list(pae_data.files)[0]
            mat = pae_data[key]
            entry['pae_mean'] = round(float(mat.mean()), 4)

        metrics.append(entry)
        print(f"  {sample_name}: pLDDT={entry['plddt']}, pTM={entry['ptm']}, "
              f"ipTM={entry['iptm']}, PAE={entry.get('pae_mean')}, PDE={entry.get('pde_mean')}")

    return metrics


# ── Summary ───────────────────────────────────────────────────────────────────

def parse_sequences(input_file):
    """Extract chain sequences from Boltz input YAML."""
    try:
        import yaml
        with open(input_file) as f:
            data = yaml.safe_load(f)
        seqs = []
        for item in data.get('sequences', []):
            for entity_type, entity in item.items():
                seqs.append({
                    'id':       entity.get('id', '?'),
                    'type':     entity_type,
                    'sequence': entity.get('sequence', ''),
                })
        return seqs
    except Exception:
        return []


def write_summary(output_dir, collected_files, metrics, params, input_file):
    """Write boltz_summary.json for the visualization node."""
    pdb_files = [f for f in collected_files if f.endswith('.pdb')]

    summary = {
        'tool':       'boltz2',
        'params':     params,
        'sequences':  parse_sequences(input_file),
        'pdb_files':  pdb_files,
        'confidence': metrics,
    }

    summary_path = os.path.join(output_dir, 'boltz_summary.json')
    with open(summary_path, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"\n  Summary written to: boltz_summary.json")
    print(f"  PDB files: {len(pdb_files)}")
    print(f"  Confidence entries: {len(metrics)}")


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='Run Boltz-2 structure prediction')
    parser.add_argument('--input',             required=True,       help='Input YAML file from node 02')
    parser.add_argument('--output-dir',        default='.',         help='Output directory')
    parser.add_argument('--diffusion-samples', type=int, default=2, help='Number of diffusion samples')
    parser.add_argument('--recycling-steps',   type=int, default=3, help='Number of recycling steps')
    parser.add_argument('--use-msa-server',    default='true',      help='Use MSA server (true/false)')
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print(f"Input:             {args.input}")
    print(f"Diffusion samples: {args.diffusion_samples}")
    print(f"Recycling steps:   {args.recycling_steps}")
    print(f"MSA server:        {args.use_msa_server}")

    # 1. Run prediction
    run_boltz_predict(
        input_file=args.input,
        output_dir=args.output_dir,
        diffusion_samples=args.diffusion_samples,
        recycling_steps=args.recycling_steps,
        use_msa_server=args.use_msa_server,
    )

    # 2. Collect output files
    print("\nCollecting outputs:")
    collected = collect_outputs(args.input, args.output_dir)

    # 3. Parse confidence metrics
    print("\nParsing confidence metrics:")
    metrics = parse_confidence_files(args.output_dir)

    # Warn if expected outputs are missing
    pdb_files = [f for f in collected if f.endswith('.pdb')]
    if not pdb_files:
        print("Warning: No PDB files found in output")
    if not metrics:
        print("Warning: No confidence JSON files found")

    # 4. Write summary for node 05
    params = {
        'diffusion_samples': args.diffusion_samples,
        'recycling_steps':   args.recycling_steps,
        'use_msa_server':    args.use_msa_server,
    }
    write_summary(args.output_dir, collected, metrics, params, args.input)

    print("\nNode 03 completed ✓")


if __name__ == '__main__':
    main()
