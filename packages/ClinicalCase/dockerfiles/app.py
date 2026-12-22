import csv
import json
import logging
import os
import shlex
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional

from celery import Celery
from filelock import FileLock
from datagrok_celery_task import DatagrokTask, Settings
from datagrok_api import DatagrokClient


settings = Settings(log_level=logging.DEBUG)
app = Celery(settings.celery_name, broker=settings.broker_url)

CORE_BINARY = Path(os.environ.get("CORE_BINARY", "/app/core"))
DEFAULT_TIMEOUT = int(os.environ.get("CORE_TIMEOUT_SECONDS", "1800"))
DATASETS_ROOT = Path(os.environ.get("DATASETS_ROOT", "/app/datasets"))
LOCKS_ROOT = Path(os.environ.get("DATASETS_LOCKS_ROOT", "/tmp/datasets_locks"))
DATASETS_ROOT.mkdir(parents=True, exist_ok=True)
LOCKS_ROOT.mkdir(parents=True, exist_ok=True)


def _ensure_core_exists() -> None:
    if not CORE_BINARY.exists():
        raise RuntimeError(f"CDISC CORE binary is missing at {CORE_BINARY}.")


def _quoted(cmd: List[str]) -> str:
    return " ".join(shlex.quote(arg) for arg in cmd)


def _run_core(arguments: List[str], timeout: Optional[int] = None) -> subprocess.CompletedProcess[str]:
    _ensure_core_exists()
    cmd = [str(CORE_BINARY), *arguments]
    logging.info("Running command: %s", _quoted(cmd))
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        check=False,
        timeout=timeout or DEFAULT_TIMEOUT,
    )
    logging.debug("Command finished with code %s", proc.returncode)
    return proc


def _append_flag(args: List[str], flag: str, value: Optional[str]) -> None:
    if value:
        args.extend([flag, value])


def _append_repeatable_flag(args: List[str], flag: str, values: Optional[List[str]]) -> None:
    if values:
        for val in values:
            if val:
                args.extend([flag, val])


def _build_validation_args(
    standard: str,
    version: Optional[str],
    data_path: str,
    output_format: str,
    options: Optional[Dict[str, object]] = None,
) -> List[str]:
    if not standard:
        raise RuntimeError("Standard is required.")
    if not data_path:
        raise RuntimeError("Data path is required.")

    args: List[str] = [
        "validate",
        "-s",
        standard,
    ]
    _append_flag(args, "--version", version)
    args.extend([
        "-d",
        data_path,
        "-of",
        output_format or "json",
    ])

    opts = options or {}
    _append_flag(args, "--cache-path", opts.get("cache_path"))
    _append_flag(args, "--custom-standard", opts.get("custom_standard"))
    _append_flag(args, "--custom-standard-version", opts.get("custom_standard_version"))
    _append_flag(args, "--custom-standard-file", opts.get("custom_standard_file"))
    _append_flag(args, "--datasets", opts.get("datasets"))
    _append_repeatable_flag(args, "-r", opts.get("rule_ids"))

    extra_args = opts.get("extra_args")
    if isinstance(extra_args, list):
        args.extend(str(arg) for arg in extra_args if arg)
    elif isinstance(extra_args, str):
        args.extend(shlex.split(extra_args))

    return args


def _sync_directory(remote_path: str, token: str, dest: Path) -> None:
    if not token:
        raise RuntimeError("USER_API_KEY was not provided by Datagrok.")
    if not settings.api_url:
        raise RuntimeError("DATAGROK_API_URL is not configured for the container.")

    logging.info(f"remote_path {remote_path}, token: {token}, dest: {dest}, settings.api_url: {settings.api_url}")
    api = DatagrokClient(api_key=token, base_url=settings.api_url)
    logging.info("Syncing %s to %s", remote_path, dest)
    api.files.sync_dir("System:AppData", remote_path, str(dest), recursive=True)
    logging.info("Sync complete: %s", dest)


def _is_number(value: str) -> bool:
    try:
        float(value)
        return True
    except ValueError:
        return False


def _csv_variables(csv_file: Path) -> List[List[object]]:
    """Describes each column of a domain CSV as a _variables.csv row: Num when every value is a
    number, Char otherwise, with the length of its longest value (8 for Num, as in SAS)."""
    with open(csv_file, newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        names = next(reader, [])
        numeric = [True] * len(names)
        lengths = [1] * len(names)
        for row in reader:
            for i, value in enumerate(row[:len(names)]):
                if value:
                    numeric[i] = numeric[i] and _is_number(value)
                    lengths[i] = max(lengths[i], len(value.encode("utf-8")))
    return [[csv_file.stem, name, name, "Num" if numeric[i] else "Char", 8 if numeric[i] else lengths[i]]
            for i, name in enumerate(names)]


def _stage_csv_study(data_dir: Path, staging_dir: Path) -> bool:
    """Links a CSV study into staging_dir with the metadata CORE requires of CSV data.

    CORE reads CSV datasets only with _datasets.csv (Filename, Label) and _variables.csv
    (dataset, variable, label, type, length) beside them, and exits with code 2 without them.
    Datagrok studies are plain domain CSVs without labels, so datasets and variables are labeled
    with their names and variable types and lengths are taken from the data.
    Returns False, staging nothing, for studies that are not CSV or carry their own _datasets.csv.
    """
    csv_files = sorted(p for p in data_dir.iterdir() if p.is_file() and p.suffix.lower() == ".csv")
    if not csv_files or any(p.name.lower() == "_datasets.csv" for p in csv_files):
        return False
    for csv_file in csv_files:
        (staging_dir / csv_file.name).symlink_to(csv_file.resolve())
    with open(staging_dir / "_datasets.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["Filename", "Label"])
        writer.writerows([p.stem, p.stem.upper()] for p in csv_files)
    with open(staging_dir / "_variables.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["dataset", "variable", "label", "type", "length"])
        for csv_file in csv_files:
            writer.writerows(_csv_variables(csv_file))
    return True

#name: Run CDISC CORE Validation
#input: string standard
#input: string version { optional: true }
#input: string data_path
#input: string output_format { optional: true }
#input: string options { optional: true }
#output: string result
@app.task(name="run_core_validate", bind=True, base=DatagrokTask)
def run_core_validate(
    self,
    standard: str,
    version: Optional[str],
    data_path: str,
    output_format: str = "json",
    options: Optional[str] = None,
    **kwargs,
) -> str:
    self.update_state(meta={"description": "Preparing CDISC CORE validation."})
    
    if not data_path:
        raise RuntimeError("data_path is required.")

    # Check if data_path is a remote path (starts with System:AppData/)
    token = kwargs.get("USER_API_KEY")
    if not token:
        raise RuntimeError("USER_API_KEY is required to sync remote data.")
    local_dir = DATASETS_ROOT / data_path
    logging.info(f"local_dir {local_dir}")
    lock_file = LOCKS_ROOT / f"{data_path.replace('/', '_')}.lock"
    logging.info(f"lock_file {lock_file}")
    with FileLock(str(lock_file), timeout=240):
        _sync_directory(data_path, token, local_dir)
    local_data_path = str(local_dir)

    # Temporarily move .sync_meta.json file if it exists (created by Datagrok file sync)
    # Validation fails if folder contains JSON files that aren't SEND datasets
    sync_meta_file = Path(local_data_path) / ".sync_meta.json"
    sync_meta_backup: Optional[Path] = None
    if sync_meta_file.exists():
        try:
            sync_meta_backup = sync_meta_file.parent / f".sync_meta.json.backup.{os.getpid()}"
            sync_meta_file.rename(sync_meta_backup)
            logging.info(f"Temporarily moved .sync_meta.json to {sync_meta_backup}")
        except OSError as e:
            logging.warning(f"Failed to move .sync_meta.json: {e}")

    # Remove studyConfig.json file if it exists
    # Validation fails if folder contains JSON files that aren't SEND datasets
    study_config_file = Path(local_data_path) / "studyConfig.json"
    if study_config_file.exists():
        try:
            study_config_file.unlink()
            logging.info(f"Removed studyConfig.json from {local_data_path}")
        except OSError as e:
            logging.warning(f"Failed to remove studyConfig.json: {e}")

    try:
        # Parse options JSON string if provided
        options_dict: Optional[Dict[str, object]] = None
        if options:
            try:
                options_dict = json.loads(options)
            except json.JSONDecodeError as e:
                raise RuntimeError(f"Invalid JSON in options parameter: {e}")

        logging.info(f"local_data_path {local_data_path}")
        self.update_state(meta={"description": "Running validation inside container."})
        with tempfile.TemporaryDirectory(prefix="core-csv-") as staging_dir:
            core_data_path = staging_dir if _stage_csv_study(local_dir, Path(staging_dir)) else local_data_path
            args = _build_validation_args(standard, version, core_data_path, output_format, options_dict)
            proc = _run_core(args)

        if proc.returncode not in (0, 1):
            raise RuntimeError(
                f"core validate failed with exit code {proc.returncode}. stderr: {proc.stderr.strip()}"
            )

        # proc.stdout contains the path to the result JSON file in format: "Output: CORE-Report-2025-12-01T18-51-22.json"
        logging.info(f"proc.stdout {proc.stdout}")
        stdout_text = proc.stdout.strip()
        if not stdout_text:
            raise RuntimeError("Validation completed but no result file path in stdout")

        # Extract filename after "Output: "
        if not stdout_text.startswith("Output: "):
            raise RuntimeError(f"Unexpected stdout format: {stdout_text}")
        
        result_file_name = stdout_text[len("Output: "):].strip()
        if not result_file_name:
            raise RuntimeError("No filename found after 'Output: ' in stdout")

        # Result file is in the working directory (/app) - use absolute path
        result_file = Path("/app") / result_file_name
        if not result_file.exists():
            raise RuntimeError(f"Result file not found: {result_file}")

        # Read and return the contents of the result file
        with open(result_file, "r", encoding="utf-8") as f:
            result_content = f.read()

        return result_content

    finally:
        # Restore .sync_meta.json file if it was moved
        if sync_meta_backup and sync_meta_backup.exists():
            try:
                sync_meta_backup.rename(sync_meta_file)
                logging.info(f"Restored .sync_meta.json to {local_data_path}")
            except OSError as e:
                logging.warning(f"Failed to restore .sync_meta.json: {e}")


@app.task(name="check_health", base=DatagrokTask)
def check_health() -> str:
    proc = _run_core(["version"], timeout=60)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or "Unable to execute CORE binary.")
    return json.dumps({"status": "ok", "version": proc.stdout.strip()})

