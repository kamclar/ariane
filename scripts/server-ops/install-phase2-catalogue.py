"""Install the pinned catalogue release on the ARIANE Ubuntu server."""

import hashlib
import json
import os
from pathlib import Path
import secrets
import subprocess
import time
import urllib.request


ROOT = Path(__file__).resolve().parents[2]
USER = "ubuntu"
PYTHON = ROOT / "venv/bin/python"
LIBRARY = ROOT.parent / "ariane-literature"
CONFIG = Path("/etc/ariane")
SNAPSHOTS = Path("/var/lib/ariane/phase2-snapshots")
CONTAINER = "ariane-phase2-postgres"
VOLUME = "ariane-phase2-postgres-data"
PORT = 55432
DATABASE = "phase2_pilot"
WEB_ROLE = "phase2_web"
DEPLOY_KEY = Path("/home/ubuntu/.ssh/ariane-literature-deploy")
KNOWN_HOSTS = Path("/home/ubuntu/.ssh/ariane-literature-known-hosts")
RELEASE = ROOT / "data/phase2/release.json"
DROPIN = Path("/etc/systemd/system/ariane.service.d/phase2.conf")


def run(*arguments, user=False, env=None, capture=False):
    command = [str(value) for value in arguments]
    if user:
        command = ["runuser", "-u", USER, "--", *command]
    return subprocess.run(command, cwd=ROOT, env=env, check=True, text=True,
                          capture_output=capture).stdout


def write_file(path, content, *, group=None):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(content, encoding="utf-8")
    temporary.chmod(0o640 if group else 0o600)
    if group:
        import pwd

        os.chown(temporary, 0, pwd.getpwnam(group).pw_gid)
    temporary.replace(path)


def settings(path, defaults):
    if not path.exists():
        write_file(path, "".join(f"{key}={value}\n" for key, value in defaults.items()))
    return dict(line.split("=", 1) for line in path.read_text().splitlines() if "=" in line)


def install_library(release):
    ssh_command = (f"ssh -i {DEPLOY_KEY} -o IdentitiesOnly=yes -o BatchMode=yes "
                   f"-o StrictHostKeyChecking=yes -o UserKnownHostsFile={KNOWN_HOSTS}")
    environment = {**os.environ, "GIT_SSH_COMMAND": ssh_command, "GIT_TERMINAL_PROMPT": "0"}
    repository = release["library"]["repository"]
    if not LIBRARY.exists():
        run("git", "clone", repository, LIBRARY, user=True, env=environment)
    if run("git", "-C", LIBRARY, "remote", "get-url", "origin", user=True, capture=True).strip() != repository:
        raise RuntimeError("Unexpected catalogue Git remote")
    if run("git", "-C", LIBRARY, "status", "--porcelain", user=True, capture=True).strip():
        raise RuntimeError("The catalogue checkout contains local changes")
    run("git", "-C", LIBRARY, "fetch", "origin", "main", user=True, env=environment)
    revision = release["library"]["revision"]
    run("git", "-C", LIBRARY, "merge-base", "--is-ancestor", revision, "origin/main", user=True)
    run("git", "-C", LIBRARY, "checkout", "--detach", revision, user=True)
    run(PYTHON, "-m", "pip", "install", "--disable-pip-version-check",
        "--requirement", ROOT / "requirements.txt", "--requirement", ROOT / "requirements-phase2.txt",
        f"{LIBRARY}[postgres]", user=True)


def start_database(release, owner):
    containers = run("docker", "container", "ls", "-a", "--format", "{{.Names}}", capture=True).splitlines()
    if CONTAINER not in containers:
        run("docker", "pull", release["postgres_image"])
        run("docker", "run", "--detach", "--name", CONTAINER, "--restart", "unless-stopped",
            "--label", "org.ariane.component=phase2-catalogue", "--memory", "512m", "--cpus", "1",
            "--publish", f"127.0.0.1:{PORT}:5432", "--env-file", CONFIG / "phase2-postgres.env",
            "--mount", f"type=volume,source={VOLUME},target=/var/lib/postgresql/data",
            release["postgres_image"])
    info = json.loads(run("docker", "inspect", CONTAINER, capture=True))[0]
    ports = {"5432/tcp": [{"HostIp": "127.0.0.1", "HostPort": str(PORT)}]}
    if (info["Config"]["Image"] != release["postgres_image"]
            or info["HostConfig"]["PortBindings"] != ports
            or info["Config"]["Labels"].get("org.ariane.component") != "phase2-catalogue"
            or not any(item.get("Name") == VOLUME and item["Destination"] == "/var/lib/postgresql/data"
                       for item in info["Mounts"])):
        raise RuntimeError("Unexpected catalogue container configuration")
    if not info["State"]["Running"]:
        run("docker", "start", CONTAINER)
    for _ in range(60):
        ready = subprocess.run(["docker", "exec", CONTAINER, "pg_isready", "-U", owner["POSTGRES_USER"],
                                "-d", DATABASE], capture_output=True)
        if ready.returncode == 0:
            return
        time.sleep(1)
    raise RuntimeError("The catalogue database did not start")


def grant_web_access(owner_url, password):
    import psycopg
    from psycopg import sql

    with psycopg.connect(owner_url, connect_timeout=5) as connection:
        exists = connection.execute("SELECT 1 FROM pg_roles WHERE rolname=%s", (WEB_ROLE,)).fetchone()
        action = "ALTER" if exists else "CREATE"
        connection.execute(sql.SQL(action + " ROLE {} LOGIN NOSUPERUSER NOCREATEDB NOCREATEROLE "
                                   "NOREPLICATION PASSWORD {}").format(sql.Identifier(WEB_ROLE), sql.Literal(password)))
        connection.execute(sql.SQL("REVOKE ALL ON DATABASE {} FROM PUBLIC").format(sql.Identifier(DATABASE)))
        connection.execute(sql.SQL("GRANT CONNECT ON DATABASE {} TO {}").format(
            sql.Identifier(DATABASE), sql.Identifier(WEB_ROLE)))
        connection.execute("REVOKE CREATE ON SCHEMA public FROM PUBLIC")
        connection.execute(sql.SQL("GRANT USAGE ON SCHEMA litevidence TO {}").format(sql.Identifier(WEB_ROLE)))
        connection.execute(sql.SQL("GRANT SELECT ON ALL TABLES IN SCHEMA litevidence TO {}").format(
            sql.Identifier(WEB_ROLE)))
        connection.execute(sql.SQL("REVOKE INSERT ON ALL TABLES IN SCHEMA litevidence FROM {}").format(
            sql.Identifier(WEB_ROLE)))
        connection.execute(sql.SQL("GRANT INSERT ON litevidence.prefill_snapshots TO {}").format(
            sql.Identifier(WEB_ROLE)))


def activate():
    DROPIN.parent.mkdir(exist_ok=True)
    previous = DROPIN.read_text() if DROPIN.exists() else None
    write_file(DROPIN, "[Unit]\nAfter=docker.service\n\n[Service]\n"
               f"EnvironmentFile={CONFIG / 'phase2-web.env'}\nReadOnlyPaths={SNAPSHOTS}\n")
    try:
        run("systemctl", "daemon-reload")
        run("systemctl", "restart", "ariane.service")
        for _ in range(60):
            try:
                with urllib.request.urlopen("http://127.0.0.1:8000/api/health", timeout=3) as response:
                    if json.load(response).get("status") == "ok":
                        print("ARIANE is healthy; the Phase 2 catalogue is enabled.")
                        return
            except (OSError, ValueError):
                pass
            time.sleep(1)
        raise RuntimeError("ARIANE did not become healthy")
    except Exception:
        if previous is None:
            DROPIN.unlink(missing_ok=True)
        else:
            write_file(DROPIN, previous)
        run("systemctl", "daemon-reload")
        run("systemctl", "restart", "ariane.service")
        raise


def main():
    import fcntl

    if os.geteuid() != 0:
        raise SystemExit("Run with sudo using ARIANE's venv/bin/python.")
    os.umask(0o027)
    with Path("/run/lock/ariane-phase2-install.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        deploy()


def deploy():
    release = json.loads(RELEASE.read_bytes())
    for dataset in [release["source"], *release.get("additional_sources", [])]:
        for source in [dataset["metadata"], dataset["scores"],
                       *dataset.get("resources", []), *dataset.get("build_inputs", [])]:
            path = (RELEASE.parent / source["path"]).resolve()
            if not path.is_relative_to(RELEASE.parent) or hashlib.sha256(path.read_bytes()).hexdigest() != source["sha256"]:
                raise RuntimeError("A pinned source file does not match the release")
    if not DEPLOY_KEY.is_file() or not KNOWN_HOSTS.is_file():
        raise RuntimeError("The server needs read-only GitHub access to ariane-literature")
    install_library(release)
    CONFIG.mkdir(exist_ok=True)
    owner = settings(CONFIG / "phase2-postgres.env", {
        "POSTGRES_USER": "phase2_owner", "POSTGRES_DB": DATABASE, "POSTGRES_PASSWORD": secrets.token_hex(32),
    })
    if owner.get("POSTGRES_DB") != DATABASE or owner.get("POSTGRES_USER") != "phase2_owner":
        raise RuntimeError("Unexpected catalogue owner settings")
    web = settings(CONFIG / "phase2-web.env", {
        "ARIANE_PHASE2_DATABASE_URL": f"postgresql://{WEB_ROLE}:{secrets.token_hex(32)}@127.0.0.1:{PORT}/{DATABASE}",
        "ARIANE_PHASE2_SNAPSHOT_DIR": str(SNAPSHOTS),
    })
    from urllib.parse import urlsplit

    web_url = urlsplit(web["ARIANE_PHASE2_DATABASE_URL"])
    if (web_url.hostname, web_url.port, web_url.username, web_url.path) != ("127.0.0.1", PORT, WEB_ROLE, f"/{DATABASE}"):
        raise RuntimeError("Unexpected web database settings")
    if web.get("ARIANE_PHASE2_SNAPSHOT_DIR") != str(SNAPSHOTS):
        raise RuntimeError("Unexpected source snapshot directory")
    write_file(CONFIG / "phase2-web.env", "".join(f"{key}={value}\n" for key, value in web.items()), group=USER)
    run("install", "-d", "-m", "0750", "-o", USER, "-g", USER, SNAPSHOTS)
    start_database(release, owner)
    from psycopg.conninfo import make_conninfo

    owner_url = make_conninfo(host="127.0.0.1", port=PORT, dbname=DATABASE, user=owner["POSTGRES_USER"],
                             password=owner["POSTGRES_PASSWORD"])
    environment = {**os.environ, **web, "ARIANE_PHASE2_DATABASE_URL": owner_url}
    run(PYTHON, "-m", "scripts.phase2_catalogue", "migrate", user=True, env=environment)
    run(PYTHON, "-m", "scripts.phase2_catalogue", "import",
        RELEASE.parent / release["source"]["metadata"]["path"],
        RELEASE.parent / release["source"]["scores"]["path"], user=True, env=environment)
    for source in release.get("additional_sources", []):
        run(PYTHON, "-m", "scripts.phase2_catalogue", "import-publication",
            RELEASE.parent / source["metadata"]["path"], RELEASE.parent / source["scores"]["path"],
            user=True, env=environment)
    grant_web_access(owner_url, web_url.password)
    run(PYTHON, "-m", "scripts.phase2_catalogue", "check", user=True, env={**os.environ, **web})
    activate()


if __name__ == "__main__":
    main()
