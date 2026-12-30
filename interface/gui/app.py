"""Окно расчёта CCR с газовым рециклом."""

import csv
from pathlib import Path
from queue import Empty, Queue
from threading import Event, Thread
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import model
from widgets import ProcessDiagram, configure_style, set_text, text_panel


def pick_file(parent, title, *, initialdir=None):
    selection = filedialog.askopenfilename(parent=parent, title=title,
                                          initialdir=initialdir,
                                          filetypes=[("Текстовые файлы", "*.txt *.tsv"), ("Все файлы", "*.*")])
    return Path(selection) if selection else None


def export_file(parent, name, text, *, settings=False):
    selection = filedialog.asksaveasfilename(parent=parent, title="Сохранить файл", initialfile=name,
                                            defaultextension=Path(name).suffix)
    if selection:
        path = Path(selection)
        path.write_text(text.render(path) if settings else text,
                        encoding="utf-8-sig" if settings else "utf-8")


def copy_text(window, text):
    window.clipboard_clear()
    window.clipboard_append(text)


def table_copy_button(parent, label, table):
    button = ttk.Menubutton(parent, text=label)
    menu = tk.Menu(button, tearoff=False)

    def copy(separator):
        text = table()
        if text:
            copy_text(button, model.table_decimals(text, separator))

    menu.add_command(label="С десятичной точкой", command=lambda: copy("."))
    menu.add_command(label="С десятичной запятой", command=lambda: copy(","))
    button.configure(menu=menu)
    return button


class App:
    def __init__(self, root):
        self.root = root
        root.title("CCR Reactor · Газовый рецикл")
        root.geometry("1020x700")
        root.minsize(780, 590)
        configure_style(root)
        self.windows = {}
        self.events = Queue()
        self.cancel_event = None
        self.outputs = {}
        self.initialization_path = None
        self.summary = "Запустите расчёт, чтобы увидеть результаты."
        self.result_source = ""
        self.inlet, self.settings = self.read_case("Default2")
        self.status = tk.StringVar(root, value="Готово к расчёту")

        main = ttk.Frame(root, padding=(12, 10))
        main.pack(fill="both", expand=True)
        toolbar = ttk.Frame(main)
        toolbar.pack(fill="x", pady=(0, 8))
        self.run_button = ttk.Button(toolbar, text="Начать расчёт", style="Run.TButton",
                                     command=lambda: self.guard(root, self.run))
        self.run_button.pack(side="left")
        self.stop_button = ttk.Button(toolbar, text="Остановить", command=self.cancel, state="disabled")
        self.stop_button.pack(side="left", padx=6)
        self.case = ttk.Combobox(toolbar, width=14, values=list(model.CASES), state="readonly")
        self.case.set("Default2")
        self.case.pack(side="right")
        self.case.bind("<<ComboboxSelected>>", lambda _: self.guard(root, self.select_case))
        ttk.Label(toolbar, text="Пример").pack(side="right", padx=8)

        panes = ttk.Panedwindow(main, orient="vertical")
        panes.pack(fill="both", expand=True)
        diagram = ttk.Frame(panes)
        panes.add(diagram, weight=3)
        ttk.Label(diagram, text="Схема контура", style="PanelTitle.TLabel").pack(fill="x")
        ProcessDiagram(diagram, self.edit_inlet, self.edit_settings,
                       lambda: self.edit_settings(recycle=True), self.show_results).pack(fill="both", expand=True)
        journal = ttk.Frame(panes)
        panes.add(journal, weight=2)
        ttk.Label(journal, text="Журнал расчёта", style="PanelTitle.TLabel").pack(fill="x")
        panel, self.log = text_panel(journal, height=8, wrap="word")
        panel.pack(fill="both", expand=True)
        self.log.configure(state="disabled")
        ttk.Label(main, textvariable=self.status, style="Muted.TLabel").pack(anchor="w", pady=(6, 0))
        root.protocol("WM_DELETE_WINDOW", self.close)
        root.after(60, self.poll)

    @staticmethod
    def read_case(name):
        folder = model.CASES[name]
        return (model.Stream.parse(model.read_text(folder / "fresh_feed_default2.txt")),
                model.Settings.load(folder / model.SETTINGS_NAME))

    @staticmethod
    def guard(parent, action):
        try:
            action()
        except (OSError, ValueError) as error:
            messagebox.showerror("CCR Reactor", str(error), parent=parent)

    def select_case(self):
        self.inlet, self.settings = self.read_case(self.case.get())
        for name in ("inlet", "settings"):
            if name in self.windows and self.windows[name].winfo_exists():
                self.windows[name].destroy()
        self.status.set(f"Загружен пример {self.case.get()}")

    def dialog(self, key, title, geometry, minimum):
        old = self.windows.get(key)
        if old is not None and old.winfo_exists():
            old.lift()
            old.focus_set()
            return None, None, None
        window = self.windows[key] = tk.Toplevel(self.root)
        window.title(f"{title} · CCR Reactor")
        window.geometry(geometry)
        window.minsize(*minimum)
        body = ttk.Frame(window, padding=12)
        body.pack(fill="both", expand=True)
        actions = ttk.Frame(body)
        actions.pack(side="bottom", fill="x", pady=(9, 0))
        ttk.Button(actions, text="Закрыть", command=window.destroy).pack(side="right")
        return window, body, actions

    def edit_inlet(self):
        window, body, actions = self.dialog("inlet", "Свежее сырьё", "660x545", (540, 430))
        if window is None:
            return
        form = ttk.Frame(body)
        form.pack(fill="x", pady=(0, 10))
        form.columnconfigure(1, weight=1)
        fields = {}
        for row, (key, label) in enumerate(model.STREAM_FIELDS.items()):
            ttk.Label(form, text=label).grid(row=row, column=0, sticky="w", padx=(0, 20), pady=3)
            fields[key] = tk.StringVar(window, self.inlet.fields[key])
            ttk.Entry(form, textvariable=fields[key]).grid(row=row, column=1, sticky="ew", pady=3)
        composition_actions = ttk.Frame(body)
        composition_actions.pack(fill="x")
        ttk.Label(composition_actions, text="Состав · компонент и молярная доля",
                  style="PanelTitle.TLabel").pack(side="left", fill="x", expand=True)
        panel, box = text_panel(body)
        panel.pack(fill="both", expand=True)
        set_text(box, self.inlet.composition)

        def collect():
            return model.Stream({key: field.get() for key, field in fields.items()}, box.get("1.0", "end-1c"))

        def load():
            path = pick_file(window, "Открыть файл сырья или таблицу состава")
            if path:
                text = model.read_text(path)
                data = (line.split("#", 1)[0].strip() for line in text.splitlines())
                first = next((line for line in data if line), "")
                key = first.replace("=", "\t", 1).partition("\t")[0].strip()
                if key in model.STREAM_FIELDS or first.startswith("["):
                    stream = model.Stream.parse(text)
                    for key, field in fields.items():
                        field.set(stream.fields[key])
                    text = stream.composition
                set_text(box, model.tabbed_composition(text, keep_comments=True))

        def paste():
            try:
                text = window.clipboard_get()
            except tk.TclError as error:
                raise ValueError("Скопируйте два столбца состава из Excel или HYSYS.") from error
            composition = model.tabbed_composition(text, keep_comments=True)
            if composition:
                set_text(box, composition)

        def apply():
            stream = collect()
            stream.render()
            self.inlet = stream
            self.case.set("")
            self.status.set("Состав сырья обновлён")
            window.destroy()

        table_copy_button(composition_actions, "Копировать", lambda: model.tabbed_composition(
            box.get("1.0", "end-1c"))).pack(side="right")
        ttk.Button(composition_actions, text="Вставить", command=lambda: self.guard(window, paste)).pack(side="right")
        ttk.Button(actions, text="Открыть TXT…", command=lambda: self.guard(window, load)).pack(side="left")
        ttk.Button(actions, text="Сохранить TXT…", command=lambda: self.guard(
            window, lambda: export_file(window, "fresh_feed.txt", collect().render()))).pack(side="left", padx=6)
        ttk.Button(actions, text="Применить", style="Run.TButton", command=lambda: self.guard(window, apply)).pack(
            side="right", padx=6)

    def edit_settings(self, *, recycle=False):
        window, body, actions = self.dialog("settings", "Настройки контура", "790x650", (590, 460))
        if recycle:
            def focus_recycle():
                box = self.settings_box
                position = box.search("[recycle]", "1.0", "end")
                if position:
                    box.mark_set("insert", position)
                    box.see(position)
                    box.focus_set()

            self.root.after_idle(focus_recycle)
        if window is None:
            return
        directory = self.settings.directory
        base = ttk.Label(body, text=f"Относительные пути от каталога {directory}", wraplength=550, style="Muted.TLabel")
        base.pack(fill="x", pady=(0, 7))
        initialization = ttk.Frame(body)
        initialization.pack(fill="x", pady=(0, 7))
        ttk.Label(initialization, text="Инициализация рецикла").pack(side="left", padx=(0, 8))
        panel, box = text_panel(body)
        self.settings_box = box
        panel.pack(fill="both", expand=True)
        set_text(box, self.settings.text)

        def collect():
            return model.Settings(box.get("1.0", "end-1c"), directory)

        def set_initialization(path):
            settings = collect().with_recycle_path("initialization_file", path)
            set_text(box, settings.text)
            position = box.search("[recycle]", "1.0", "end")
            if position:
                box.see(position)

        def choose_initialization():
            folder = model.OUTPUT_DIRECTORY if model.OUTPUT_DIRECTORY.is_dir() else directory
            path = pick_file(window, "Выбрать файл инициализации рецикла", initialdir=folder)
            if path:
                set_initialization(path)

        ttk.Button(initialization, text="Выбрать TXT…", command=lambda: self.guard(
            window, choose_initialization)).pack(side="left")
        ttk.Button(initialization, text="Сбросить", command=lambda: self.guard(
            window, lambda: set_initialization(None))).pack(side="left", padx=6)

        def load():
            nonlocal directory
            path = pick_file(window, "Открыть настройки контура")
            if path:
                settings = model.Settings.load(path)
                directory = settings.directory
                base.configure(text=f"Относительные пути от каталога {directory}")
                set_text(box, settings.text)

        def apply():
            settings = collect()
            settings.validate()
            self.settings = settings
            self.case.set("")
            self.status.set("Настройки контура обновлены")
            window.destroy()

        ttk.Button(actions, text="Открыть TXT…", command=lambda: self.guard(window, load)).pack(side="left")
        ttk.Button(actions, text="Сохранить TXT…", command=lambda: self.guard(
            window, lambda: export_file(window, model.SETTINGS_NAME, collect(), settings=True))).pack(side="left", padx=6)
        ttk.Button(actions, text="Применить", style="Run.TButton", command=lambda: self.guard(window, apply)).pack(
            side="right", padx=6)

    def show_results(self):
        window, body, actions = self.dialog("results", "Потоки и отчёт", "885x600", (680, 430))
        if window is None:
            return
        self.result_status = ttk.Label(body, style="Muted.TLabel")
        self.result_status.pack(fill="x", pady=(0, 6))
        notebook = ttk.Notebook(body)
        notebook.pack(fill="both", expand=True)
        panel = ttk.Frame(notebook)
        notebook.add(panel, text="Продукты")
        self.products = ttk.Treeview(panel, columns=("metric", "gas", "liquid"), show="headings")
        for key, label, width in (("metric", "Параметр или компонент", 270), ("gas", "Net H₂", 180),
                                  ("liquid", "Net Liquid", 180)):
            self.products.heading(key, text=label)
            self.products.column(key, width=width, anchor="w" if key == "metric" else "e")
        self.products.tag_configure("alternate", background="#edf3f5")
        scroll = ttk.Scrollbar(panel, orient="vertical", command=self.products.yview)
        scroll.pack(side="right", fill="y")
        self.products.configure(yscrollcommand=scroll.set)
        self.products.pack(fill="both", expand=True)
        self.output_boxes, self.output_buttons = {}, {}
        for key, title, button_text in (("stream", "Горячий выход", "Поток TXT…"),
                                        ("report", "Отчёт", "Отчёт TXT…"), ("hysys", "Таблица HYSYS", "HYSYS TXT…")):
            panel, self.output_boxes[key] = text_panel(notebook)
            notebook.add(panel, text=title)

            def save(output=key):
                self.guard(window, lambda: export_file(window, model.OUTPUT_FILES[output], self.outputs[output]))

            self.output_buttons[key] = ttk.Button(actions, text=button_text, command=save)
            self.output_buttons[key].pack(side="left", padx=(0, 6))
        self.copy_hysys_button = table_copy_button(actions, "Копировать таблицу", lambda: self.outputs.get("hysys", ""))
        self.copy_hysys_button.pack(side="left")
        initialization = ttk.Frame(notebook, padding=8)
        notebook.add(initialization, text="Инициализация")
        self.initialization_location = ttk.Label(initialization, style="Muted.TLabel", wraplength=610)
        self.initialization_location.pack(anchor="w", pady=(0, 6))

        def save_initialization():
            export_file(window, self.initialization_path.name, self.outputs["initialization"])

        self.initialization_button = ttk.Button(initialization, text="Сохранить копию TXT…", command=lambda: self.guard(
            window, save_initialization))
        self.initialization_button.pack(anchor="w", pady=(0, 6))
        panel, self.initialization_box = text_panel(initialization)
        panel.pack(fill="both", expand=True)
        self.refresh_results()

    def refresh_results(self):
        window = self.windows.get("results")
        if window is None or not window.winfo_exists():
            return
        status = f"{self.summary} · {self.result_source}" if self.result_source else self.summary
        self.result_status.configure(text=status)
        for key, box in self.output_boxes.items():
            set_text(box, self.outputs.get(key, ""), readonly=True)
            self.output_buttons[key].configure(state="normal" if key in self.outputs else "disabled")
        self.copy_hysys_button.configure(state="normal" if "hysys" in self.outputs else "disabled")
        path = self.initialization_path
        self.initialization_location.configure(text=str(path) if path else "Файл появится после успешного расчёта.")
        self.initialization_button.configure(state="normal" if path else "disabled")
        set_text(self.initialization_box, self.outputs.get("initialization", ""), readonly=True)
        self.products.delete(*self.products.get_children())
        rows = csv.reader(self.outputs.get("hysys", "").splitlines(), delimiter="\t")
        for row in rows:
            if row[:3] == ["Stream", "Net H2", "Net Liquid"]:
                break
        for index, row in enumerate(rows):
            if len(row) != 3:
                break
            self.products.insert("", "end", values=row, tags=("alternate",) if index % 2 else ())

    def run(self):
        inlet = self.inlet.render()
        settings = self.settings
        model.find_solver()
        cancel = self.cancel_event = Event()
        self.outputs = {}
        self.initialization_path = None
        self.summary = "Выполняется расчёт…"
        self.result_source = self.case.get() or "Пользовательский режим"
        self.status.set(self.summary)
        self.run_button.configure(state="disabled")
        self.case.configure(state="disabled")
        self.stop_button.configure(state="normal")
        set_text(self.log, "Расчёт запущен.\n", readonly=True)
        self.refresh_results()

        def worker():
            try:
                code, outputs, path = model.solve(inlet, settings, lambda line: self.events.put(("log", line)), cancel)
            except model.Cancelled:
                self.events.put(("finished", ("Расчёт остановлен", {}, None)))
            except (OSError, ValueError) as error:
                self.events.put(("log", str(error)))
                self.events.put(("finished", ("Ошибка расчёта · см. журнал", {}, None)))
            else:
                if code == 0:
                    message = "Расчёт завершён и файл инициализации сохранён"
                elif outputs:
                    message = "Получен промежуточный результат · см. журнал"
                else:
                    message = "Ошибка расчёта · см. журнал"
                self.events.put(("finished", (message, outputs, path)))

        Thread(target=worker, daemon=True).start()

    def poll(self):
        while True:
            try:
                event, value = self.events.get_nowait()
            except Empty:
                break
            if event == "log":
                set_text(self.log, value + "\n", readonly=True, append=True)
            else:
                self.cancel_event = None
                self.summary, self.outputs, self.initialization_path = value
                self.status.set(self.summary)
                set_text(self.log, self.summary + "\n", readonly=True, append=True)
                self.run_button.configure(state="normal")
                self.case.configure(state="readonly")
                self.stop_button.configure(state="disabled")
                self.refresh_results()
        self.root.after(60, self.poll)

    def cancel(self):
        if self.cancel_event:
            self.cancel_event.set()
            self.status.set("Остановка…")
            self.stop_button.configure(state="disabled")

    def close(self):
        if self.cancel_event:
            self.cancel()
            self.root.after(100, self.close)
        else:
            self.root.destroy()


def main():
    root = tk.Tk()
    try:
        App(root)
    except (OSError, ValueError) as error:
        root.withdraw()
        messagebox.showerror("CCR Reactor", str(error), parent=root)
        root.destroy()
        return
    root.mainloop()


if __name__ == "__main__":
    main()
