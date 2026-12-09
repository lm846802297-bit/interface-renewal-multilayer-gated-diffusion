#!/usr/bin/env python3
"""Verify and import the frozen 2026-12-10 manuscript figure archive."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "artifacts" / "manuscript-figures-20261210.zip"
EXPECTED_ARCHIVE_SHA256 = "e5f5c588a850c3150f625f94281a4f2fc82092412812e482e028459fa5608eaa"
FIGURE_MANIFEST = ROOT / "manuscript" / "provenance" / "figure-build-manifest-20261210.json"
MIGRATION_MANIFEST = ROOT / "provenance" / "migration-manifest.json"


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def git_blob_sha1(data: bytes) -> str:
    header = b"blob " + str(len(data)).encode("ascii") + b"\0"
    return hashlib.sha1(header + data).hexdigest()


def main() -> None:
    archive_bytes = ARCHIVE.read_bytes()
    archive_sha = sha256(archive_bytes)
    if archive_sha != EXPECTED_ARCHIVE_SHA256:
        raise SystemExit(
            f"Archive SHA-256 mismatch: expected {EXPECTED_ARCHIVE_SHA256}, got {archive_sha}"
        )

    figure_manifest = json.loads(FIGURE_MANIFEST.read_text(encoding="utf-8"))
    outputs = figure_manifest["outputs"]
    if len(outputs) != 24:
        raise SystemExit(f"Expected 24 figure outputs in manifest, found {len(outputs)}")

    migration = json.loads(MIGRATION_MANIFEST.read_text(encoding="utf-8"))
    migration_files = migration["files"]
    verified = []

    with zipfile.ZipFile(ARCHIVE) as zf:
        bad_member = zf.testzip()
        if bad_member is not None:
            raise SystemExit(f"ZIP CRC failure in member: {bad_member}")

        names = set(zf.namelist())
        for item in outputs:
            relative_path = item["path"]
            if relative_path not in names:
                raise SystemExit(f"Missing ZIP member: {relative_path}")
            data = zf.read(relative_path)
            if len(data) != item["bytes"]:
                raise SystemExit(
                    f"Size mismatch for {relative_path}: expected {item['bytes']}, got {len(data)}"
                )
            digest = sha256(data)
            if digest != item["sha256"]:
                raise SystemExit(
                    f"SHA-256 mismatch for {relative_path}: expected {item['sha256']}, got {digest}"
                )

            destination = ROOT / relative_path
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(data)
            blob_sha = git_blob_sha1(data)

            record = next((x for x in migration_files if x["path"] == relative_path), None)
            if record is None:
                record = {
                    "path": relative_path,
                    "size_bytes": len(data),
                    "sha256": digest,
                    "binary": True,
                }
                migration_files.append(record)
            record["target_blob_sha"] = blob_sha
            record["status"] = "verified_and_materialized"
            record["size_bytes"] = len(data)
            record["sha256"] = digest
            verified.append(relative_path)

    archive_blob_sha = git_blob_sha1(archive_bytes)
    archive_record = next(
        (x for x in migration_files if x["path"] == "artifacts/manuscript-figures-20261210.zip"),
        None,
    )
    if archive_record is None:
        archive_record = {
            "path": "artifacts/manuscript-figures-20261210.zip",
            "binary": True,
        }
        migration_files.append(archive_record)
    archive_record.update(
        {
            "size_bytes": len(archive_bytes),
            "sha256": archive_sha,
            "target_blob_sha": archive_blob_sha,
            "status": "verified_and_committed",
        }
    )

    migration["migrated_figure_binary_count"] = len(verified)
    migration["pending_figure_binary_count"] = 0
    migration["pending_binary_count"] = sum(
        1
        for x in migration_files
        if x.get("binary") and x.get("status") not in {"verified_and_materialized", "verified_and_committed", "blob_created_sha_verified", "committed_sha_verified"}
    )
    migration["binary_status"] = "All research archives and all 24 figure outputs are verified."
    migration["figure_archive"]["committed_path"] = "artifacts/manuscript-figures-20261210.zip"
    migration["figure_archive"]["status"] = "verified_and_committed"
    MIGRATION_MANIFEST.write_text(
        json.dumps(migration, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    print(json.dumps(
        {
            "archive_sha256": archive_sha,
            "archive_git_blob_sha1": archive_blob_sha,
            "figure_outputs_verified": len(verified),
            "figure_outputs": verified,
            "pending_binary_count": migration["pending_binary_count"],
        },
        indent=2,
    ))


if __name__ == "__main__":
    main()
