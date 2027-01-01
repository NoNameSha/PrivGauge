"""Identify the deterministic streams. OpenDP always provides fresh noise."""
import hashlib
import os
import re

def run_id():
    value = os.environ.get("PG_RUN_ID", "original")
    if not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", value):
        raise ValueError("Use a 1–80 character alphanumeric run ID with '.', '_' or '-'.")
    return value

def scope(tag):
    value = run_id()
    if value == "original":
        return tag
    return f"independent/{value}/{tag}"

def describe():
    value = run_id()
    return {
        "run_id": value,
        "namespace_sha256": hashlib.sha256(scope("streams").encode()).hexdigest(),
        "streams": ["pilot masks", "pilot noise", "scoring", "decoder", "evaluation masks"],
        "service_noise": "fresh OpenDP randomness, independent of run_id",
    }

if __name__ == "__main__":
    import json
    print(json.dumps(describe(), sort_keys=True, indent=2))
