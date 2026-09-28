"""PURPOSE: Fixed-mask inference with measured time and memory.
BIOLOGICAL MEANING: Compare identical native residues under identical masking.
INPUT: Model/backbone, ragged DataLoader, alphabet and device.
OUTPUT: Per-example metrics and JSON-compatible aggregate measurements.
SHAPES: One forward uses tokens [1,L+2], logits [1,L+2,V]; no model padding.
MATH: Metrics normalize over canonical 20 amino acids and aggregate by family.
PREREQUISITES: eval/no_grad, wall-clock timing, RSS vs CUDA allocation.
SOURCES: https://github.com/facebookresearch/esm ; https://psutil.readthedocs.io/
https://pytorch.org/docs/stable/generated/torch.cuda.max_memory_allocated.html
"""
import threading
import time
import psutil
import torch
from .metrics import score, aggregate


def evaluate(model, loader, alphabet, *, device="cpu", plain=False, transform=None):
    """Time evaluation excluding model loading; sample process RSS every 10 ms.

    RSS may miss shorter spikes; it includes model/data/process overhead. CUDA
    reports allocator peak separately. Transforms keep native evaluation masks.
    """
    model.eval()
    # Some isolated PID namespaces expose no /proc entry for the current PID.
    # Missing memory telemetry must not turn an otherwise valid model score
    # into a failed experiment, and it must never be fabricated as zero.
    try:
        process = psutil.Process()
        peak = [process.memory_info().rss]
    except (psutil.Error, OSError):
        process = None
        peak = []
    stop = threading.Event()
    def monitor():
        while not stop.wait(.01):
            try:
                peak[0] = max(peak[0], process.memory_info().rss)
            except (psutil.Error, OSError):
                break
    thread = threading.Thread(target=monitor, daemon=True) if process else None
    if thread:
        thread.start()
    gpu = torch.device(device).type == "cuda"
    if gpu:
        torch.cuda.synchronize(device)
        torch.cuda.reset_peak_memory_stats(device)
    start = time.perf_counter()
    rows = []
    try:
        with torch.no_grad():
            for batch in loader:
                for sample in batch:
                    sample = sample.to(device)
                    x = sample.example if transform is None else transform(sample)
                    logits = model(x.binder_tokens)["logits"] if plain else model(
                        x.binder_tokens, x.target_tokens, x.graph)
                    rows.append(dict(example_id=sample.example_id, family=sample.family,
                        positions=x.mask.nonzero().flatten().cpu().tolist(),
                        **score(logits, x.labels, x.mask, alphabet)))
        if gpu:
            torch.cuda.synchronize(device)
    finally:
        elapsed = time.perf_counter()-start
        stop.set()
        if thread:
            thread.join()
    if process:
        try:
            peak.append(process.memory_info().rss)
        except (psutil.Error, OSError):
            pass
    return dict(rows=rows, **aggregate(rows), runtime_seconds=elapsed,
        examples_per_second=len(rows)/elapsed,
        sampled_peak_rss_bytes=max(peak) if peak else None,
        peak_cuda_allocated_bytes=torch.cuda.max_memory_allocated(device) if gpu else None)
