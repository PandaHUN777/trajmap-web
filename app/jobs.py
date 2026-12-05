"""CRUD for the jobs table. The queue is FIFO."""

from __future__ import annotations

import json
import uuid
from datetime import datetime, timezone
from typing import Optional

from . import db as db_module


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def create_job(session_id: str, function: str, params: dict) -> str:
    job_id = uuid.uuid4().hex
    conn = db_module.get_connection()
    try:
        conn.execute(
            "INSERT INTO jobs (id, session_id, function, params_json, status, created_at) "
            "VALUES (?, ?, ?, ?, 'queued', ?)",
            (job_id, session_id, function, json.dumps(params), _now()),
        )
        conn.commit()
    finally:
        conn.close()
    return job_id


def get_job(job_id: str) -> Optional[dict]:
    conn = db_module.get_connection()
    try:
        row = conn.execute("SELECT * FROM jobs WHERE id = ?", (job_id,)).fetchone()
    finally:
        conn.close()
    if row is None:
        return None
    return _row_to_dict(row)


def claim_next_job() -> Optional[dict]:
    """Atomically take the oldest queued job and mark it running."""
    conn = db_module.get_connection()
    try:
        conn.execute("BEGIN IMMEDIATE")
        row = conn.execute(
            "SELECT * FROM jobs WHERE status = 'queued' ORDER BY created_at LIMIT 1"
        ).fetchone()
        if row is None:
            conn.commit()
            return None
        conn.execute(
            "UPDATE jobs SET status = 'running', started_at = ? WHERE id = ?",
            (_now(), row["id"]),
        )
        conn.commit()
    finally:
        conn.close()
    return _row_to_dict(row)


def mark_finished(job_id: str, outputs: list[str], metadata: dict) -> None:
    conn = db_module.get_connection()
    try:
        conn.execute(
            "UPDATE jobs SET status = 'finished', outputs_json = ?, finished_at = ? WHERE id = ?",
            (json.dumps({"outputs": outputs, "metadata": metadata}), _now(), job_id),
        )
        conn.commit()
    finally:
        conn.close()


def mark_failed(job_id: str, error_message: str) -> None:
    conn = db_module.get_connection()
    try:
        conn.execute(
            "UPDATE jobs SET status = 'failed', error_message = ?, finished_at = ? WHERE id = ?",
            (error_message, _now(), job_id),
        )
        conn.commit()
    finally:
        conn.close()


def _row_to_dict(row) -> dict:
    result = dict(row)
    result["params"] = json.loads(result.pop("params_json") or "{}")
    outputs_raw = result.pop("outputs_json", None)
    result["outputs"] = json.loads(outputs_raw) if outputs_raw else None
    return result
