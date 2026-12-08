"""Robust, non-fatal progress updates for Windows and concurrent GUI polling."""
from pathlib import Path
import json, os, threading, time, uuid

def write_progress(output_dir, message, attempts=10, retry_delay=0.05):
    """Write progress.json atomically where possible; UI progress must not abort analysis."""
    directory = Path(output_dir)
    target = directory / "progress.json"
    temp = directory / f".progress-{os.getpid()}-{threading.get_ident()}-{uuid.uuid4().hex}.tmp"
    payload = json.dumps({"message": str(message)}, ensure_ascii=False)
    try:
        directory.mkdir(parents=True, exist_ok=True)
        temp.write_text(payload, encoding="utf-8")
    except OSError:
        return False
    try:
        for attempt in range(max(1, int(attempts))):
            try:
                os.replace(temp, target)
                return True
            except OSError:
                if attempt + 1 < attempts:
                    time.sleep(max(0.0, retry_delay))
        return False
    finally:
        try: temp.unlink(missing_ok=True)
        except OSError: pass
