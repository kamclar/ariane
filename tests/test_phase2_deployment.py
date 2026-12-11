import hashlib
import importlib.util
import json
import os
from pathlib import Path
import uuid

import pytest


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("phase2_installer", ROOT / "scripts/server-ops/install-phase2-catalogue.py")
installer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(installer)


def test_pinned_source_files_keep_original_bytes():
    directory = ROOT / "data/phase2"
    release = json.loads((directory / "release.json").read_bytes())
    for kind in ("metadata", "scores"):
        source = release["source"][kind]
        assert hashlib.sha256((directory / source["path"]).read_bytes()).hexdigest() == source["sha256"]
    metadata = json.loads((directory / release["source"]["metadata"]["path"]).read_bytes())
    assert metadata["urn"] == release["source"]["dataset_id"]
    assert metadata["numVariants"] == release["validation"]["rows"]


@pytest.mark.parametrize("previous", [None, "[Service]\nEnvironmentFile=/etc/ariane/previous.env\n"])
def test_failed_activation_restores_previous_service_setting(tmp_path, monkeypatch, previous):
    dropin = tmp_path / "service.d/phase2.conf"
    if previous is not None:
        dropin.parent.mkdir()
        dropin.write_text(previous)
    monkeypatch.setattr(installer, "DROPIN", dropin)
    commands = []
    monkeypatch.setattr(installer, "run", lambda *args: commands.append(args))
    monkeypatch.setattr(installer.time, "sleep", lambda seconds: None)

    def unavailable(*args, **kwargs):
        raise OSError("Service is unavailable")

    monkeypatch.setattr(installer.urllib.request, "urlopen", unavailable)
    with pytest.raises(RuntimeError, match="healthy"):
        installer.activate()
    if previous is None:
        assert not dropin.exists()
    else:
        assert dropin.read_text() == previous
    assert commands[-2:] == [("systemctl", "daemon-reload"), ("systemctl", "restart", "ariane.service")]


def test_web_role_can_store_prefills_without_modifying_sources(monkeypatch):
    psycopg = pytest.importorskip("psycopg")
    from psycopg import sql
    from psycopg.conninfo import make_conninfo

    dsn = os.environ.get("LITEVIDENCE_TEST_DSN")
    if not dsn:
        pytest.skip("LITEVIDENCE_TEST_DSN is required")
    name = "phase2_permissions_" + uuid.uuid4().hex
    role = name + "_web"
    password = uuid.uuid4().hex
    monkeypatch.setattr(installer, "WEB_ROLE", role)
    monkeypatch.setattr(installer, "DATABASE", name)
    with psycopg.connect(dsn, autocommit=True) as connection:
        connection.execute(sql.SQL("CREATE DATABASE {}").format(sql.Identifier(name)))
    owner_url = make_conninfo(dsn, dbname=name)
    try:
        with psycopg.connect(owner_url) as connection:
            connection.execute("CREATE SCHEMA litevidence")
            for table in ("measurements", "prefill_snapshots", "usage_references"):
                connection.execute(sql.SQL("CREATE TABLE litevidence.{} (id integer)").format(sql.Identifier(table)))
        installer.grant_web_access(owner_url, password)
        with psycopg.connect(owner_url) as connection:
            connection.execute(sql.SQL("GRANT INSERT ON litevidence.usage_references TO {}").format(
                sql.Identifier(role)))
        installer.grant_web_access(owner_url, password)
        with psycopg.connect(make_conninfo(owner_url, user=role, password=password)) as connection:
            connection.execute("SELECT * FROM litevidence.measurements")
            connection.execute("INSERT INTO litevidence.prefill_snapshots VALUES (1)")
            for table in ("measurements", "prefill_snapshots", "usage_references"):
                for privilege in ("UPDATE", "DELETE"):
                    assert not connection.execute("SELECT has_table_privilege(%s, %s)",
                                                  (f"litevidence.{table}", privilege)).fetchone()[0]
            assert not connection.execute("SELECT has_table_privilege('litevidence.measurements','INSERT')").fetchone()[0]
            assert not connection.execute("SELECT has_table_privilege('litevidence.usage_references','INSERT')").fetchone()[0]
            assert not connection.execute("SELECT has_schema_privilege('public','CREATE')").fetchone()[0]
            assert not connection.execute("SELECT has_schema_privilege('litevidence','CREATE')").fetchone()[0]
            assert not connection.execute("SELECT has_database_privilege(current_database(),'CREATE')").fetchone()[0]
    finally:
        with psycopg.connect(dsn, autocommit=True) as connection:
            connection.execute(sql.SQL("DROP DATABASE {} WITH (FORCE)").format(sql.Identifier(name)))
            connection.execute(sql.SQL("DROP ROLE IF EXISTS {}").format(sql.Identifier(role)))
