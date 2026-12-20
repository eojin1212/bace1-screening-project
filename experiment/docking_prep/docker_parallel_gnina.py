#!/usr/bin/env python3
"""Run GNINA in parallel across shards of a multi-ligand SDF inside the Docker container,
recording exact wall-clock GPU time, throughput, and peak VRAM/GPU utilization.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import tempfile
import threading
import time
from pathlib import Path


def split_sdf_blocks(sdf_path: Path) -> list[str]:
    text = sdf_path.read_text(encoding="utf-8", errors="replace")
    raw_blocks = text.split("$$$$")
    blocks: list[str] = []
    for blk in raw_blocks:
        stripped = blk.strip("\r\n")
        if not stripped:
            continue
        # Ensure original first line (title) is preserved even if blank, so only strip leading blank lines after $$$$
        # Wait: after $$$$, there is a single newline before the next molecule's title line.
        b = blk
        if b.startswith("\r\n"):
            b = b[2:]
        elif b.startswith("\n"):
            b = b[1:]
        if not b.strip():
            continue
        if not b.endswith("\n"):
            b += "\n"
        blocks.append(b + "$$$$\n")
    return blocks


def monitor_gpu(stop_event: threading.Event, stats: dict) -> None:
    vram_samples: list[int] = []
    util_samples: list[int] = []
    while not stop_event.is_set():
        try:
            out = subprocess.check_output(
                [
                    "nvidia-smi",
                    "--query-gpu=memory.used,utilization.gpu",
                    "--format=csv,noheader,nounits",
                ],
                text=True,
                stderr=subprocess.DEVNULL,
            ).strip()
            if out:
                first_line = out.splitlines()[0]
                mem_s, util_s = [x.strip() for x in first_line.split(",")[:2]]
                vram_samples.append(int(mem_s))
                util_samples.append(int(util_s))
        except Exception:
            pass
        stop_event.wait(0.5)
    stats["vram_samples_count"] = len(vram_samples)
    stats["peak_vram_mib"] = max(vram_samples) if vram_samples else None
    stats["mean_vram_mib"] = round(sum(vram_samples) / len(vram_samples), 1) if vram_samples else None
    stats["peak_gpu_util_pct"] = max(util_samples) if util_samples else None
    stats["mean_gpu_util_pct"] = round(sum(util_samples) / len(util_samples), 1) if util_samples else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--autobox_ligand", required=True)
    ap.add_argument("--ligand_sdf", required=True)
    ap.add_argument("--out_sdf", required=True)
    ap.add_argument("--out_meta", required=True)
    ap.add_argument("--cnn", default="default")
    ap.add_argument("--autobox_add", type=float, default=4.0)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num_modes", type=int, default=9)
    ap.add_argument("--cnn_scoring", default="rescore")
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cpu_per_worker", type=int, default=0)
    args = ap.parse_args()

    blocks = split_sdf_blocks(Path(args.ligand_sdf))
    n_total = len(blocks)
    if n_total == 0:
        raise RuntimeError(f"No molecules found in {args.ligand_sdf}")

    n_workers = max(1, min(args.workers, n_total))
    total_cpus = os.cpu_count() or 8
    cpu_per_worker = args.cpu_per_worker if args.cpu_per_worker > 0 else max(1, min(8, (total_cpus - 2) // n_workers))

    Path(args.out_sdf).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_meta).parent.mkdir(parents=True, exist_ok=True)

    gpu_stats: dict = {}
    stop_evt = threading.Event()
    mon_thread = threading.Thread(target=monitor_gpu, args=(stop_evt, gpu_stats), daemon=True)
    mon_thread.start()

    t0 = time.perf_counter()
    shard_timings: list[dict] = []

    with tempfile.TemporaryDirectory(prefix="gnina_shards_") as tmp:
        tmp_dir = Path(tmp)
        shards: list[list[str]] = [[] for _ in range(n_workers)]
        for i, blk in enumerate(blocks):
            shards[i % n_workers].append(blk)

        procs: list[tuple[int, int, float, subprocess.Popen, Path, Path]] = []
        for w_idx, shard_blocks in enumerate(shards):
            in_shard = tmp_dir / f"in_{w_idx}.sdf"
            out_shard = tmp_dir / f"out_{w_idx}.sdf"
            log_shard = tmp_dir / f"log_{w_idx}.txt"
            in_shard.write_text("".join(shard_blocks), encoding="utf-8")

            cmd = [
                "gnina",
                "-r", args.receptor,
                "-l", str(in_shard),
                "--autobox_ligand", args.autobox_ligand,
                "--autobox_add", str(args.autobox_add),
                "--exhaustiveness", str(args.exhaustiveness),
                "--num_modes", str(args.num_modes),
                "--cnn_scoring", args.cnn_scoring,
                "--seed", str(args.seed),
                "--cpu", str(cpu_per_worker),
                "--device", "0",
                "-o", str(out_shard),
            ]
            if args.cnn and args.cnn != "default":
                cmd.extend(["--cnn", args.cnn])
            w_t0 = time.perf_counter()
            log_f = open(log_shard, "w", encoding="utf-8")
            p = subprocess.Popen(cmd, stdout=log_f, stderr=subprocess.STDOUT)
            procs.append((w_idx, len(shard_blocks), w_t0, p, out_shard, log_shard, log_f))

        # Wait for all shards
        for w_idx, n_mols, w_t0, p, out_shard, log_shard, log_f in procs:
            rc = p.wait()
            log_f.close()
            w_dt = time.perf_counter() - w_t0
            if rc != 0:
                err_txt = log_shard.read_text(encoding="utf-8", errors="replace")[-2000:]
                raise RuntimeError(f"gnina worker {w_idx} failed (rc={rc}):\n{err_txt}")
            shard_timings.append({
                "worker": w_idx,
                "n_instances": n_mols,
                "seconds": round(w_dt, 2),
            })

        # Concatenate output SDFs
        with open(args.out_sdf, "w", encoding="utf-8") as fout:
            for _, _, _, _, out_shard, _, _ in procs:
                if out_shard.exists():
                    fout.write(out_shard.read_text(encoding="utf-8", errors="replace"))

    wall_s = time.perf_counter() - t0
    stop_evt.set()
    mon_thread.join(timeout=2.0)

    meta = {
        "receptor": args.receptor,
        "autobox_ligand": args.autobox_ligand,
        "ligand_sdf": args.ligand_sdf,
        "out_sdf": args.out_sdf,
        "cnn": args.cnn,
        "autobox_add": args.autobox_add,
        "exhaustiveness": args.exhaustiveness,
        "num_modes": args.num_modes,
        "cnn_scoring": args.cnn_scoring,
        "seed": args.seed,
        "n_instances": n_total,
        "workers": n_workers,
        "cpu_per_worker": cpu_per_worker,
        "wall_seconds": round(wall_s, 2),
        "sec_per_instance": round(wall_s / n_total, 3),
        "instances_per_min": round(n_total / (wall_s / 60.0), 2),
        "gpu_stats": gpu_stats,
        "shards": shard_timings,
    }
    Path(args.out_meta).write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == "__main__":
    main()
