#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Author: O. Bayley
Description: *Brief script description*.
"""
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Author: O. Bayley
Description: A GUI application for analyzing chromatogram data using CustomTKinter and Matplotlib.
"""

import os
import json
from pathlib import Path
import tkinter as tk
from tkinter import filedialog

import customtkinter as ctk
import pandas as pd
import seaborn as sns
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

from ct_components.ct_analyser_simple import Analyser


class CTKTable(ctk.CTkFrame):
    """A class for creating a table using CustomTKinter from a pandas DataFrame."""

    def __init__(self, master, dataframe, *args, **kwargs):
        super().__init__(master, *args, **kwargs)
        self.dataframe = dataframe.T  # Transpose the DataFrame
        self._create_table()

    def _create_table(self):
        """Creates and packs the table into the master frame."""
        row_height = 8
        column_width = 90
        corner_radius = 2
        border_width = 6
        border_color = 'black'
        index_font = ctk.CTkFont(family="Helvetica", size=12, weight="bold")
        data_font = ctk.CTkFont(family="Helvetica", size=12, weight="normal")

        for j, (index, row) in enumerate(self.dataframe.iterrows()):
            self._add_index_cell(j, index, column_width, row_height, index_font, border_width, border_color, corner_radius)
            for i, value in enumerate(row):
                self._add_data_cell(j, i, value, column_width, row_height, data_font, border_width, border_color, corner_radius)

    def _add_index_cell(self, row_index, index, width, height, font, border_width, border_color, corner_radius):
        """Adds an index cell to the table."""
        frame = ctk.CTkFrame(self, border_width=border_width, border_color=border_color, corner_radius=corner_radius, fg_color='#333333')
        frame.grid(row=row_index, column=0, sticky="nsew")
        label = ctk.CTkTextbox(frame, width=width, height=height, font=font, text_color='white', fg_color="transparent", border_width=0)
        label.insert("0.0", str(index))
        label.configure(state="disabled")
        label.pack(fill="both", expand=True, padx=3, pady=1)

    def _add_data_cell(self, row_index, col_index, value, width, height, font, border_width, border_color, corner_radius):
        """Adds a data cell to the table."""
        frame = ctk.CTkFrame(self, border_width=border_width, border_color=border_color, corner_radius=corner_radius, fg_color="transparent")
        frame.grid(row=row_index, column=col_index + 1, sticky="nsew")
        label = ctk.CTkTextbox(frame, width=width, height=height, font=font, text_color='white', fg_color="transparent", border_width=0)
        label.insert("0.0", str(value))
        label.configure(state="disabled")
        label.pack(fill="both", expand=True, padx=1, pady=1)


class ChromatogramAnalyzerGUI(ctk.CTk):
    """Main GUI application for analyzing chromatogram data."""

    def __init__(self):
        super().__init__()
        self.active_file = None
        self.search_path = r"C:\Users\obayley\Documents\UPLCMS_Data\FGT_Sequence_30-7-24.rslt"
        self.sett_entries = {}
        self.analysis_settings = None
        self.settings_file_path = os.path.join(os.path.dirname(__file__), 'settings_files', 'analysis_settings.json')

        self.load_settings()
        self._setup_gui()

    def _setup_gui(self):
        """Sets up the main GUI components."""
        self._setup_window()
        self._setup_search_bar()
        self.sett_tab, self.file_tab = self._setup_tabs()
        self._setup_file_search()
        self.scroll_file_list_frame = self._setup_scroll_list(self.file_tab)
        self.scroll_sett_list_frame = self._setup_scroll_list(self.sett_tab)
        self._update_file_list()
        self._add_settings_entries()
        self._setup_visualisation_bar()
        self.info_frame = self._setup_info_frame()
        self.plot_frame = self._setup_plot_frame()
        self.chrom = self.get_chrom_data()
        self.plot_data()
        self._setup_data_table(self.get_chrom_df())

    def _setup_window(self):
        """Configures the main window settings."""
        ctk.set_appearance_mode("dark")
        ctk.set_default_color_theme("blue")
        self.title("Chromatogram Analyzer")
        self.geometry("1000x700")

    def _setup_search_bar(self):
        """Creates the directory search bar."""
        dir_search_frame = ctk.CTkFrame(self, height=25, corner_radius=0)
        dir_search_frame.pack(side='top', pady=5, ipadx=25, fill='x')

        file_label = ctk.CTkLabel(dir_search_frame, text="UPLC Data Dir:")
        file_label.pack(side='left', pady=5, padx=10)

        file_entry = ctk.CTkEntry(dir_search_frame, width=400, placeholder_text=self.search_path, state="disabled")
        file_entry.pack(side='left', pady=5, padx=10)

        browse_button = ctk.CTkButton(dir_search_frame, width=75, text="Browse", command=self.browse_file)
        browse_button.pack(side='left', pady=5, padx=10)

    def _setup_tabs(self):
        """Creates tabs for settings and files."""
        panel_width = 350
        tabview = ctk.CTkTabview(self, corner_radius=2, width=panel_width)
        tabview.pack(side='right', fill='y')
        sett_tab = tabview.add("Settings")
        file_tab = tabview.add("Files")
        tabview.set("Settings")
        return sett_tab, file_tab

    def _setup_file_search(self):
        """Adds a file search filter."""
        filter_frame = ctk.CTkFrame(self.file_tab)
        filter_frame.pack(side='top')
        file_filter_label = ctk.CTkLabel(filter_frame, text="Filter File Names:")
        file_filter_label.pack(side='left', pady=5, padx=10)
        file_filter_entry = ctk.CTkEntry(filter_frame)
        file_filter_entry.pack(side='left', pady=5, padx=10)

    def _setup_scroll_list(self, master):
        """Creates a scrollable list frame."""
        scrollable_list_frame = ctk.CTkScrollableFrame(master)
        scrollable_list_frame.pack(side='top', fill='both', expand=True)
        return scrollable_list_frame

    def _update_file_list(self):
        """Updates the list of files in the specified directory."""
        if os.path.exists(self.search_path):
            self.clear_frame(self.scroll_file_list_frame)
            for file in next(os.walk(self.search_path))[2]:
                if file.endswith('.dx'):
                    self._add_file_button(file)

    def _add_file_button(self, file):
        """Adds a button for a file in the file list."""
        file_button = ctk.CTkButton(
            master=self.scroll_file_list_frame,
            text=file,
            fg_color="transparent",
            border_width=0,
            hover_color=("#D3D3D3", "#535353"),
            corner_radius=0,
            command=lambda: self.set_active_file(file)
        )
        file_button.pack(anchor='nw', pady=1, padx=1, expand=True)

    def set_active_file(self, file):
        """Sets the active file for analysis."""
        self.active_file = file

    def _add_settings_entries(self):
        """Adds entries for analysis settings."""
        settings_entries = [
            {'name': 'Min Wavelength:', 'key': 'min_wavelength', 'min_val': 190},
            {'name': 'Max Wavelength:', 'key': 'max_wavelength', 'max_val': 600},
            {'name': 'Min Peak Picking Time:', 'key': 'min_elution_time'},
            {'name': 'Max Peak Picking Time:', 'key': 'max_elution_time'},
            {'name': 'Baseline Model:', 'key': 'baseline_model', 'val_list': ["flatfit", "asls", "arpls"]},
            {'name': 'Smoothing Penalty:', 'key': 'baseline_smoothness'},
            {'name': 'Baseline Smoothing Filter:', 'key': 'baseline_smooth_filter', 'val_list': ['False', 'True']},
            {'name': 'Min Prominence:', 'key': 'min_prominence'},
            {'name': 'Min Rel Prominence:', 'key': 'min_rel_prominence', 'min_val': 0, 'max_val': 1},
            {'name': 'Peak Maxima:', 'key': 'peak_maxima_identification', 'val_list': ["max", "mean", "weighted_mean"]},
            {'name': 'Peak Split Threshold:', 'key': 'split_threshold', 'min_val': 0, 'max_val': 1},
            {'name': 'Max Comps Per Peak:', 'key': 'max_peak_comps', 'min_val': 1},
            {'name': 'Peak Model:', 'key': 'peak_model', 'val_list': ["Bemg", "BiGaussian", "BiGaussianTailing", "FraiserSuzuki"]},
            {'name': 'Expand Peak Borders:', 'key': 'expand_peak_boarders', 'val_list': ['True', 'False']},
            {'name': 'Peak Width Cutoff:', 'key': 'border_max_peak_cutoff', 'min_val': 0, 'max_val': 1},
            {'name': 'Min R2 For Deconv.:', 'key': 'explained_threshold', 'min_val': 0, 'max_val': 1},
            {'name': 'Max Peak Distance:', 'key': 'max_peak_distance'},
        ]

        for entry in settings_entries:
            self._add_entry(**entry)

    def _add_entry(self, name, key, master=None, min_val=None, max_val=None, val_list=None):
        """Adds a single entry to the settings tab."""
        if master is None:
            master = self.scroll_sett_list_frame

        entry_frame = ctk.CTkFrame(master=master, bg_color='transparent', corner_radius=0)
        entry_frame.pack(side='top', fill='x')

        top_frame = ctk.CTkFrame(master=entry_frame, fg_color='transparent', height=15, corner_radius=0)
        top_frame.pack(side='top', fill='x')

        if max_val is not None:
            self._add_limit_label(top_frame, f"max: {max_val}", side='right')
        if min_val is not None:
            self._add_limit_label(top_frame, f"min: {min_val}", side='right')

        param_label = ctk.CTkLabel(master=entry_frame, text=name, font=ctk.CTkFont(size=13, weight='bold'), fg_color="transparent")
        param_label.pack(side='left', padx=10)

        default_value = tk.StringVar(master=entry_frame, value=self.analysis_settings.get(key)) if self.analysis_settings and key in self.analysis_settings else None

        entry = ctk.CTkOptionMenu(master=entry_frame, width=80, values=val_list) if val_list else ctk.CTkEntry(master=entry_frame, width=80, textvariable=default_value)
        entry.pack(side='right', padx=5)

        self.sett_entries[key] = entry

    def _add_limit_label(self, master, text, side):
        """Adds a label for min/max values."""
        label = ctk.CTkLabel(master=master, text=text, text_color=('#979da2', '#565b5e'), fg_color="transparent", font=ctk.CTkFont(size=12), height=15)
        label.pack(side=side, padx=10)

    def save_settings(self):
        """Saves the current settings to a JSON file."""
        settings = {name: entry.get() for name, entry in self.sett_entries.items()}
        with open(self.settings_file_path, 'w') as f:
            json.dump(settings, f)

    def load_settings(self):
        """Loads settings from a JSON file."""
        if Path(self.settings_file_path).exists():
            with open(self.settings_file_path, 'r', encoding='utf-8') as infile:
                settings = json.load(infile)
                self.analysis_settings = settings

    def _setup_visualisation_bar(self):
        """Creates the visualisation bar for viewing parameters."""
        visualisation_frame = ctk.CTkFrame(self, height=25, corner_radius=0)
        visualisation_frame.pack(side='top', padx=10, pady=0, fill='x')

        self._add_label_and_entry(visualisation_frame, 'Min Viewing Time')
        self._add_label_and_entry(visualisation_frame, 'Max Viewing Time')

        update_button = ctk.CTkButton(visualisation_frame, width=75, text="Update")
        update_button.pack(side='left', pady=5, padx=10)

    def _add_label_and_entry(self, master, label_text):
        """Adds a label and entry field to the visualisation bar."""
        label = ctk.CTkLabel(master, text=label_text, fg_color="transparent")
        label.pack(side='left', padx=10)
        entry = ctk.CTkEntry(master)
        entry.pack(side='left', padx=10)

    def _setup_info_frame(self):
        """Creates the info frame for displaying data information."""
        info_frame = ctk.CTkScrollableFrame(self, orientation="horizontal", height=85, corner_radius=5)
        info_frame.pack(side='bottom', padx=10, ipady=5, ipadx=5, fill='x')
        return info_frame

    def _setup_plot_frame(self):
        """Creates the frame for displaying plots."""
        plot_frame = ctk.CTkFrame(self)
        plot_frame.pack(side="right", fill='both', expand=True, padx=10, pady=10)
        return plot_frame

    @staticmethod
    def clear_frame(frame):
        """Clears all widgets from a frame."""
        for widget in frame.winfo_children():
            widget.destroy()

    def get_chrom_df(self):
        """Returns a DataFrame of chromatogram data."""
        components = self.chrom.all_components()
        data = [
            {
                'Elution Time': round(self.chrom.time[component.elution_time], 2),
                'Integral': round(component.integral, 0)
            }
            for component in components
        ]
        return pd.DataFrame(data)

    def _setup_data_table(self, df):
        """Creates and displays a data table."""
        df_table = CTKTable(master=self.info_frame, dataframe=df)
        df_table.pack(anchor='w', fill='both', expand=True, padx=10, pady=10)

    def get_chrom_data(self):
        """Retrieves chromatogram data for analysis."""
        filepath = r"C:\Users\obayley\Documents\Project_Notes\SuFEX\Early_Results\Merve - NN_10_02.dx"
        analyser = Analyser()
        return analyser.run_analysis(filepath)

    def plot_data(self):
        """Plots the chromatogram data."""
        sns.set_theme(style="ticks")

        ax = self.chrom.plot(color="white")
        fig = ax.get_figure()

        self._customize_plot(ax, fig, "Chromatogram")

        canvas = FigureCanvasTkAgg(fig, master=self.plot_frame)
        canvas.draw()
        canvas.get_tk_widget().pack(fill='both', expand=True)

        toolbar = NavigationToolbar2Tk(canvas, self.plot_frame)
        toolbar.update()
        toolbar.pack(side="bottom")

    @staticmethod
    def _customize_plot(ax, fig, title):
        """Customizes the plot appearance."""
        ax.set_title(title, color="white", fontsize=18)
        ax.set_xlabel("Elution Time (min)", color="white", fontsize=16)
        ax.set_ylabel("Absorbance", color="white", fontsize=16)
        ax.tick_params(axis='x', colors='white')
        ax.tick_params(axis='y', colors='white')

        fig.patch.set_facecolor('#2e2e2e')
        ax.set_facecolor('#2e2e2e')
        for spine in ax.spines.values():
            spine.set_edgecolor('white')
        sns.despine()

    def browse_file(self):
        """Opens a file dialog to browse for a directory."""
        dir_path = filedialog.askdirectory()
        if dir_path:
            self.search_path = dir_path
            self._update_file_list()


if __name__ == "__main__":
    app = ChromatogramAnalyzerGUI()
    app.mainloop()
