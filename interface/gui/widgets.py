"""Оформление окна и схема циркуляции газа."""

import tkinter as tk
from tkinter import ttk


BACKGROUND = "#edf1f3"
WHITE = "#ffffff"
INK = "#223139"
TEAL = "#087c83"
LINE = "#bfd0d5"
HEADER = "#e1eaed"
FONT = "Segoe UI"


def configure_style(root):
    root.configure(background=BACKGROUND)
    style = ttk.Style(root)
    style.theme_use("clam")
    style.configure(".", font=(FONT, 10), background=BACKGROUND, foreground=INK, bordercolor=LINE)
    style.configure("TButton", padding=(10, 5), background=WHITE)
    style.map("TButton", background=[("active", HEADER)])
    style.configure("Run.TButton", background=TEAL, foreground=WHITE)
    style.map("Run.TButton", background=[("disabled", HEADER), ("active", "#096b73")],
              foreground=[("disabled", "#4b6269")])
    style.configure("Diagram.TButton", padding=(8, 4), background=WHITE, bordercolor=LINE)
    style.configure("PanelTitle.TLabel", font=(FONT, 10, "bold"), background=HEADER, padding=(10, 6))
    style.configure("Muted.TLabel", foreground="#4d626b")
    style.configure("TEntry", fieldbackground=WHITE, padding=(6, 4))
    style.configure("TCombobox", padding=(6, 4))
    style.configure("TNotebook.Tab", padding=(11, 7))
    style.configure("Treeview", rowheight=26, background=WHITE, fieldbackground=WHITE)
    style.configure("Treeview.Heading", background=HEADER, font=(FONT, 10, "bold"))


def text_panel(parent, height=8, wrap="none"):
    frame = ttk.Frame(parent)
    frame.columnconfigure(0, weight=1)
    frame.rowconfigure(0, weight=1)
    box = tk.Text(frame, height=height, width=40, wrap=wrap, padx=9, pady=6,
                  borderwidth=0, highlightthickness=1, highlightbackground=LINE,
                  highlightcolor=TEAL, background=WHITE, foreground=INK, font=("Consolas", 10))
    box.grid(row=0, column=0, sticky="nsew")
    vertical = ttk.Scrollbar(frame, orient="vertical", command=box.yview)
    vertical.grid(row=0, column=1, sticky="ns")
    box.configure(yscrollcommand=vertical.set)
    if wrap == "none":
        horizontal = ttk.Scrollbar(frame, orient="horizontal", command=box.xview)
        horizontal.grid(row=1, column=0, sticky="ew")
        box.configure(xscrollcommand=horizontal.set)
    return frame, box


def set_text(box, text, *, readonly=False, append=False):
    box.configure(state="normal")
    if not append:
        box.delete("1.0", "end")
    box.insert("end", text)
    if append:
        box.see("end")
    if readonly:
        box.configure(state="disabled")


class ProcessDiagram(tk.Canvas):
    def __init__(self, parent, inlet, settings, separator, results):
        super().__init__(parent, background=WHITE, height=355, highlightthickness=0, takefocus=False)
        self.buttons = [
            ttk.Button(self, text=title, command=command, style="Diagram.TButton")
            for title, command in (("Свежее сырьё", inlet), ("Реактор CCR", settings),
                                   ("Сепаратор", separator), ("Потоки и отчёт", results))
        ]
        self.bind("<Configure>", self.draw)

    def draw(self, event):
        self.delete("all")
        scale = max(0.1, min(event.width / 850, event.height / 320, 1.45))
        origin_x = (event.width - 850 * scale) / 2
        origin_y = (event.height - 320 * scale) / 2

        def xy(x, y):
            return origin_x + x * scale, origin_y + y * scale

        def pipe(*points, dashed=False):
            coords = [coordinate for point in points for coordinate in xy(*point)]
            self.create_line(*coords, fill=TEAL, width=2.5 * scale, arrow="last",
                             arrowshape=tuple(part * scale for part in (10, 13, 5)),
                             dash=(6, 4) if dashed else None)

        def vessel(x, y, width, height, bands):
            self.create_oval(*xy(x - width / 2, y - height / 2),
                             *xy(x + width / 2, y + height / 2), fill="#e7f3f3",
                             outline=TEAL, width=2 * scale)
            for dy in bands:
                self.create_line(*xy(x - width * 0.46, y + dy), *xy(x + width * 0.46, y + dy),
                                 fill=TEAL, width=2 * scale)

        for start, end in ((110, 278), (415, 510), (602, 745)):
            pipe((start, 128), (end, 128))
        pipe((556, 166), (556, 244), (222, 244), (222, 128), dashed=True)
        self.create_text(*xy(389, 267), text="Газовый рецикл", font=(FONT, 10), fill=TEAL)
        for start, end in ((322, 332), (362, 372)):
            self.create_line(*xy(start, 128), *xy(end, 128), fill=TEAL, width=2 * scale)
        for center in (307, 347, 387):
            vessel(center, 128, 31, 78, (-12, 5))
        vessel(556, 128, 91, 63, (0,))
        for button, position in zip(self.buttons, ((121, 181), (347, 193), (556, 72), (735, 181))):
            self.create_window(*xy(*position), window=button)
