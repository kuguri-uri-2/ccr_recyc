"""Подготовка входных файлов и запуск консольного решателя CCR."""

from dataclasses import dataclass
from datetime import datetime
import math
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from threading import Event, Thread
from uuid import uuid4


ROOT = Path(__file__).resolve().parents[2]
CASES = {"Default2": ROOT / "examples", "case32": ROOT / "new_cases" / "case32"}
OUTPUT_DIRECTORY = ROOT / "output"
SETTINGS_NAME = "ccr_recycle_weighted_coke.txt"
STREAM_FIELDS = {
    "temperature_C": "Температура, °C",
    "pressure_kPa": "Абсолютное давление, кПа",
    "molar_flow_kmol_h": "Мольный расход, кмоль/ч",
}
PATH_KEYS = {
    "mechanism_file", "kinetics_file", "thermo_file", "molecular_weights_file",
    "units_reference_file", "calibration_file", "calibration_reference_file",
    "separator_properties_file", "refsrk_components_file", "refsrk_interactions_directory",
    "initialization_file", "save_initialization_file",
}
OUTPUT_FILES = {
    "stream": "outlet.txt",
    "report": "outlet.txt.report.txt",
    "hysys": "outlet.txt.hysys.txt",
}
DECIMAL_CELL = re.compile(r"[+-]?(?:[0-9]+[.,][0-9]*|[.,][0-9]+)(?:[eE][+-]?[0-9]+)?")


def read_text(path):
    data = path.read_bytes()
    encoding = "utf-16" if data.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    try:
        text = data.decode(encoding)
    except UnicodeDecodeError:
        text = data.decode("mbcs" if os.name == "nt" else "cp1251")
    return text.replace("\r\n", "\n").replace("\r", "\n")


def tabbed_composition(text, *, keep_comments=False):
    rows = []
    for line in text.splitlines():
        data, marker, comment = line.partition("#")
        data = data.strip().removesuffix("\\").rstrip()
        if data:
            columns = data.split("=", 1) if "=" in data else data.split(maxsplit=1)
            row = "\t".join(column.strip() for column in columns)
            rows.append(f"{row}  #{comment}" if keep_comments and marker else row)
        elif keep_comments:
            rows.append(line)
    return "\n".join(rows).strip()


def table_decimals(text, separator):
    other = "," if separator == "." else "."
    return "\n".join(
        "\t".join(cell.replace(other, separator) if DECIMAL_CELL.fullmatch(cell) else cell
                  for cell in line.split("\t"))
        for line in text.split("\n")
    )


def settings_path_value(path, directory):
    try:
        relative = Path(os.path.relpath(path, directory))
    except ValueError:  # Windows paths on different drives.
        relative = path
    for candidate in (relative.as_posix(), path.as_posix()):
        if not any(character in candidate for character in "#=\r\n"):
            return candidate
    raise ValueError(f"Формат настроек не поддерживает символы в пути «{path}».")


@dataclass
class Stream:
    fields: dict
    composition: str

    @classmethod
    def parse(cls, content):
        fields, composition = {}, []
        in_composition = False
        for line in content.splitlines():
            data = line.split("#", 1)[0].strip()
            if not in_composition and data == "[mole_fractions]":
                in_composition = True
            elif in_composition:
                composition.append(line)
            elif data:
                columns = data.split("=", 1) if "=" in data else data.split("\t", 1)
                if len(columns) != 2:
                    raise ValueError(f"Проверьте строку потока «{line}».")
                key, value = (part.strip() for part in columns)
                if key not in STREAM_FIELDS or key in fields:
                    raise ValueError(f"Проверьте параметр потока «{key}».")
                fields[key] = value
        if fields.keys() != STREAM_FIELDS.keys() or not in_composition:
            raise ValueError("В файле потока нужны температура, давление, расход и раздел [mole_fractions].")
        return cls(fields, "\n".join(composition).strip())

    def render(self):
        values = []
        for key, label in STREAM_FIELDS.items():
            value = self.fields[key].strip().replace(",", ".")
            try:
                finite = math.isfinite(float(value)) and "_" not in value
            except ValueError:
                finite = False
            if not finite:
                raise ValueError(f"Введите число в поле «{label}».")
            values.append(f"{key} = {value}")
        if not any(line.split("#", 1)[0].strip() for line in self.composition.splitlines()):
            raise ValueError("Введите молярные доли свежего сырья.")
        composition = tabbed_composition(self.composition, keep_comments=True)
        return "\n".join(values) + f"\n\n[mole_fractions]\n{composition}\n"


@dataclass
class Settings:
    text: str
    directory: Path

    @classmethod
    def load(cls, path):
        settings = cls(read_text(path), path.resolve().parent)
        settings.validate()
        return settings

    def validate(self):
        lines = self.text.splitlines()
        if not lines or lines[0].strip() != "# CCR_SECTION_V1":
            raise ValueError("Первая строка настроек должна быть # CCR_SECTION_V1.")
        if not any(line.split("#", 1)[0].strip() == "[recycle]" for line in lines):
            raise ValueError("Добавьте раздел [recycle] в файл настроек контура.")

    def _recycle_path_line(self, lines, key):
        self.validate()
        start = next(index for index, line in enumerate(lines) if line.split("#", 1)[0].strip() == "[recycle]") + 1
        for index in range(start, len(lines)):
            data = lines[index].split("#", 1)[0].strip()
            if data.startswith("["):
                break
            name, equals, value = data.partition("=")
            if equals and name.strip() == key:
                return index, value.strip()
        return start, None

    def recycle_path(self, key):
        _, value = self._recycle_path_line(self.text.splitlines(), key)
        return self.directory / value if value else None

    def with_recycle_path(self, key, path):
        lines = self.text.splitlines()
        index, value = self._recycle_path_line(lines, key)
        if path is None:
            if value is not None:
                del lines[index]
        else:
            new_line = f"{key} = {settings_path_value(path, self.directory)}"
            if value is None:
                lines.insert(index, new_line)
            else:
                _, comment, explanation = lines[index].partition("#")
                lines[index] = new_line + (f"  #{explanation}" if comment else "")
        return Settings("\n".join(lines) + "\n", self.directory)

    def render(self, destination):
        self.validate()
        lines = []
        for line in self.text.splitlines():
            data, comment, explanation = line.partition("#")
            key, separator, value = data.partition("=")
            if separator and key.strip() in PATH_KEYS and value.strip():
                path = self.directory / value.strip()
                line = f"{key.strip()} = {settings_path_value(path, destination.parent)}"
                if comment:
                    line += f"  #{explanation}"
            lines.append(line)
        return "\n".join(lines) + "\n"


def find_solver():
    filename = "ccr_model.exe" if os.name == "nt" else "ccr_model"
    for directory in (ROOT / "build", ROOT / "build" / "Release", ROOT / "bin"):
        executable = directory / filename
        if executable.is_file():
            return executable
    raise FileNotFoundError("Соберите ccr_model по инструкции в README.md.")


class Cancelled(Exception):
    pass


def solve(inlet, settings, log, cancel):
    if cancel.is_set():
        raise Cancelled()
    executable = find_solver()
    initialization_path = settings.recycle_path("save_initialization_file")
    if initialization_path is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        initialization_path = OUTPUT_DIRECTORY / f"recycle_initialization_{timestamp}_{uuid4().hex[:8]}.txt"
        settings = settings.with_recycle_path("save_initialization_file", initialization_path)
    with TemporaryDirectory(prefix="ccr-") as temporary:
        folder = Path(temporary)
        (folder / "feed.txt").write_text(inlet, encoding="utf-8")
        config = folder / "settings.txt"
        config.write_text(settings.render(config), encoding="utf-8-sig")
        command = [str(executable), "solve-recycle", "feed.txt", OUTPUT_FILES["stream"], config.name]
        options = {"creationflags": subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {}
        with subprocess.Popen(command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, encoding="utf-8", errors="replace", **options) as process:
            finished = Event()

            def watch_cancel():
                while not finished.wait(0.1):
                    if cancel.is_set():
                        process.terminate()
                        return

            watcher = Thread(target=watch_cancel, daemon=True)
            watcher.start()
            try:
                for line in process.stdout:
                    log(line.rstrip("\n"))
                code = process.wait()
            finally:
                finished.set()
                watcher.join()
        if cancel.is_set():
            raise Cancelled()
        outputs = {key: read_text(folder / name) for key, name in OUTPUT_FILES.items()
                   if (folder / name).is_file()}
        if code == 0:
            outputs["initialization"] = read_text(initialization_path)
            return code, outputs, initialization_path.resolve()
        return code, outputs, None
