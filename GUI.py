#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Author: O. Bayley
Description: A GUI application for analyzing chromatogram data using CustomTKinter and Matplotlib.
"""

import os
import json
import copy

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import tkinter as tk
import customtkinter as ctk

from tkinter import filedialog, messagebox
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from ct_components.ct_analyser_simple import Analyser


# ----------------------------------------------------------------------------------

class ChromatogramAnalyzerGUI(ctk.CTk):
    """Main GUI application for analyzing chromatogram data."""

    def __init__(self):
        super().__init__()

        self.settings_file_path = os.path.join(os.path.dirname(__file__), 'settings_files', 'analysis_settings.json')
        self.analysis_settings = self.load_settings()

        self.active_file = None
        self.selected_sample = None
        self.filtered_file_list = []
        self.search_path = ""
        self.sett_entries = {}
        self.file_types = self.analysis_settings['file_tags']['data_file_type']
        self.chrom = None
        self.current_df = None

        self.appearance_mode = "dark"
        self.set_plot_colours()
        self._setup_gui()

    def _setup_gui(self):
        """Sets up the main GUI components."""
        self.minsize(1300, 700)
        self._setup_root_application_window()
        self._add_dir_search_bar_to_root()
        self.sett_frame, self.file_frame, self.spectra_tab = self._add_sett_and_files_to_root()
        self._update_file_list_in_files_frame()
        self.info_frame = self._setup_info_frame()
        self.plot_frame = self._setup_plot_frame()

        self.fig, self.ax = plt.subplots()
        self.plot_data(self.fig, self.ax)
        self._setup_data_table()

        # self.chrom = self.get_chrom_data()
        # self._setup_data_table(df=self.get_chrom_df())

    def set_plot_colours(self):
        """Sets the plot colours based on the light or dark mode setting"""
        if self.appearance_mode == "light":
            self.plot_label_colour = "black"
            self.plot_facecolour = '#ffffff'
        else:
            self.plot_label_colour = "white"
            self.plot_facecolour = '#2e2e2e'

    def _setup_root_application_window(self):
        """Configures the main window settings."""
        ctk.set_appearance_mode(self.appearance_mode)
        ctk.set_default_color_theme("blue")
        self.title("Chromatogram Analyzer")
        self.geometry("1100x700")

    def _add_dir_search_bar_to_root(self):
        """Creates the directory search bar at the top of the window."""
        dir_search_frame = ctk.CTkFrame(self, height=25, corner_radius=0)
        dir_search_frame.pack(side='top', pady=5, ipadx=25, fill='x')

        file_label = ctk.CTkLabel(dir_search_frame, text="UPLC Data Dir:")
        file_label.pack(side='left', pady=5, padx=10)

        self._file_entry = ctk.CTkLabel(dir_search_frame, width=300, text=self.search_path)
        self._file_entry.pack(side='left', pady=5, padx=10)

        browse_button = ctk.CTkButton(dir_search_frame, width=75, text="Browse", command=self.browse_file)
        browse_button.pack(side='left', pady=5, padx=10)

    def _add_sett_and_files_to_root(self):
        """Creates tabs for the settings and file searching/editing."""
        panel_width = 350
        tabview = ctk.CTkTabview(self, corner_radius=2, width=panel_width)
        tabview.pack(side='right', fill='y')
        sett_tab = tabview.add("Settings")
        file_tab = tabview.add("Files")
        spectra_tab = tabview.add("Spectra")
        tabview.set("Settings")

        self._add_filter_to_files_frame(file_tab)
        self._add_file_selection_names_to_files_frame(file_tab)
        self._add_load_button_to_files_frame(file_tab)
        self._add_batch_process_button_to_files_frame(file_tab)
        file_frame = self._add_scroll_list(file_tab)
        sett_frame = self._add_scroll_list(sett_tab)
        self._add_settings_buttons_to_sett_frame(sett_frame)
        self._add_settings_entries(sett_frame)
        self._add_entry(master=spectra_tab, name='Spectrum Extraction Time (min):', key='spectrum_time')

        # Add a button to the spectra tab to extract and display the spectrum
        show_spec_button = ctk.CTkButton(master=spectra_tab, text="Show Spectrum", command=self.show_spectrum)
        show_spec_button.pack(side='top', pady=5)

        return sett_frame, file_frame, spectra_tab

    def get_spectrum_data(self, chrom, time, min_wl=None, max_wl=None):
        """
        Extract the spectrum for a specific time point from the chromatogram.
        """
        if time < chrom.time.min() or time > chrom.time.max():
            raise ValueError(
                f"Target time {time} is out of range. Available range: {chrom.time.min()} to {chrom.time.max()}"
            )

        min_wl = min_wl if min_wl is not None else chrom.wavelength.min()
        max_wl = max_wl if max_wl is not None else chrom.wavelength.max()

        wavelengths = np.array([wl for wl in chrom.wavelength if min_wl <= wl <= max_wl])

        # Extract the specified wavelength range (this call may modify the chromatogram in place)
        chrom.extract_wavelength(min_wavelength=min_wl, max_wavelength=max_wl, inplace=True)

        time_idx, _ = chrom.closest_time(time)
        absorbance = chrom.data[:, time_idx]

        return pd.DataFrame({"wavelength": wavelengths, "absorbance": absorbance})

    def show_spectrum(self):
        """Extracts and displays the spectrum from the loaded chromatogram."""
        # Ensure a chromatogram is loaded
        if self.chrom is None:
            messagebox.showwarning("No Data", "Please load a chromatogram first!")
            return

        try:
            # Get the extraction time from the settings entry
            spectrum_time = float(self.sett_entries["spectrum_time"].get())

            # Extract the spectrum using the helper method
            spec_df = self.get_spectrum_data(self.chrom, spectrum_time)

            # Create a new Matplotlib figure for the spectrum
            fig, ax = plt.subplots()
            ax.plot(spec_df["wavelength"], spec_df["absorbance"])

            # Customize the plot with dark theme settings
            ax.set_title(f"Extracted Spectrum at {spectrum_time} min", color=self.plot_label_colour, fontsize=11)
            ax.set_xlabel("Wavelength", color=self.plot_label_colour, fontsize=9)
            ax.set_ylabel("Absorbance", color=self.plot_label_colour, fontsize=9)
            ax.tick_params(axis='x', colors=self.plot_label_colour)
            ax.tick_params(axis='y', colors=self.plot_label_colour)
            fig.patch.set_facecolor(self.plot_facecolour)
            ax.set_facecolor(self.plot_facecolour)
            for spine in ax.spines.values():
                spine.set_edgecolor(self.plot_label_colour)
            sns.despine(fig=fig, ax=ax)
            fig.subplots_adjust(left=0.06, right=0.98, top=0.95, bottom=0.09)

            # Clear any existing canvas in the spectra tab if present
            if hasattr(self, 'spectrum_canvas'):
                self.spectrum_canvas.get_tk_widget().destroy()
                self.spectrum_toolbar.destroy()

            # Create and pack the new canvas in the spectra tab
            self.spectrum_canvas = FigureCanvasTkAgg(fig, master=self.spectra_tab)
            self.spectrum_canvas.draw()
            self.spectrum_canvas.get_tk_widget().pack(fill="both", expand=True)

            # Add a navigation toolbar if desired
            self.spectrum_toolbar = NavigationToolbar2Tk(self.spectrum_canvas, self.spectra_tab)
            self.spectrum_toolbar.update()
            self.spectrum_toolbar.pack(side="bottom")

        except Exception as e:
            messagebox.showerror("Error", str(e))


    def _add_filter_to_files_frame(self, file_tab):
        """Adds a file search filter."""
        filter_frame = ctk.CTkFrame(file_tab)
        filter_frame.pack(side='top')
        file_filter_label = ctk.CTkLabel(filter_frame, text="Filter File Names:")
        file_filter_label.pack(side='left', pady=5, padx=10)
        self._file_filter_entry = ctk.CTkEntry(filter_frame)
        self._file_filter_entry.bind("<Return>", self._update_file_filter)
        self._file_filter_entry.pack(side='left', pady=5, padx=10)

    def _add_file_selection_names_to_files_frame(self, file_tab):
        """Adds display of the current file and background."""
        top_frame = ctk.CTkFrame(file_tab)
        top_frame.pack(side='top')
        bottom_frame = ctk.CTkFrame(file_tab)
        bottom_frame.pack(side='top')

        selected_file_label = ctk.CTkLabel(master=top_frame, text="Selected Sample:", anchor="w")
        selected_file_label.pack(side='left', pady=1, padx=10)
        self.selected_sample = ctk.CTkLabel(master=top_frame, text=self.active_file)
        self.selected_sample.pack(side='left', pady=1, padx=10)

        bkg_file_label = ctk.CTkLabel(master=bottom_frame, text="Background Sample:", anchor="w")
        bkg_file_label.pack(side='left', pady=1, padx=10)
        self._bkg_file = ctk.CTkLabel(master=bottom_frame, text="<Automatic>")
        self._bkg_file.pack(side='left', pady=1, padx=10)

    def _add_load_button_to_files_frame(self, file_tab):
        """Adds button to load the chromatogra,"""
        file_button = ctk.CTkButton(
            master=file_tab,
            text="Load Chromatogram",
            height=20,
            command=self.load_chromatogram
        )
        file_button.pack(side='top', pady=1, padx=1)
        spacer_frame = ctk.CTkFrame(file_tab, height=15)
        spacer_frame.pack(side='top')

    def load_chromatogram(self):
        """Loads the chromatogram from the selected file"""
        if not self.active_file:
            print("Cannot load chromatogram, no file selected!")
        path = os.path.join(self.search_path, self.active_file)
        self.chrom = self.get_chrom_data(path)
        ax = self.chrom.plot(color="white")
        fig = ax.get_figure()
        self.plot_data(fig, ax)

    def _add_batch_process_button_to_files_frame(self, file_tab):
        """Adds button to batch-process all files"""
        file_button = ctk.CTkButton(
            master=file_tab,
            text="Process All",
            height=20,
            command=self.batch_process
        )
        file_button.pack(side='top', pady=1, padx=1)
        spacer_frame = ctk.CTkFrame(file_tab, height=15)
        spacer_frame.pack(side='top')

    def batch_process(self):
        """Process all files in the active directory (using the filter)."""
        # find specific settings and optional calibration curve for files.
        settings_prefix = "analysis_settings"
        settings_filenames = [filename for filename in os.listdir(self.search_path) if filename.startswith(settings_prefix)]

        if len(settings_filenames) > 0:
            print("Found file-specific settings: " + str(settings_filenames))
        else:
            settings_filenames = [None]

        original_settings_path = self.settings_file_path
        all_compounds = None
        for settings_filename in settings_filenames:
            if settings_filename is not None:
                self.settings_file_path = os.path.join(self.search_path, settings_filename)
                self.analysis_settings = self.load_settings()
            if "calibration_settings" not in self.analysis_settings.keys():
                self.analysis_settings["calibration_settings"] = {}

            # Set light mode for exporting plots
            old_appearance_mode = self.appearance_mode
            self.appearance_mode = "light"
            self.set_plot_colours()

            # process each individual file
            all_peaks = pd.DataFrame()
            for file in self.filtered_file_list:
                try:
                    chrom_name = os.path.basename(file).split('.')[0]
                    chrom = self.get_chrom_data(file)
                    analyser = Analyser(self.analysis_settings)
                    processed_chrom = analyser.process_chrom(chrom)
                    peaks = self.get_chrom_df(processed_chrom)

                    # Add file column, since data comes from multiple files.
                    peaks.insert(0, "File", chrom_name)
                    # Add compound conc. and id based on calibration curve
                    peaks["Compound"] = ""
                    peaks["Concentration"] = 0.0
                    peaks["delta_t"] = 0.0
                    for name, calibration in self.analysis_settings["calibration_settings"].items():
                        peaks["delta_t"] = abs(peaks["Elution Time"] - calibration["Elution Time"])
                        # take best matching r.t. and check if it is close enough.
                        # (very rough approach)
                        best_match_id = peaks["delta_t"].idxmin()
                        if peaks.loc[best_match_id, "delta_t"] <= calibration["max_delta_t"]:
                            peaks.loc[best_match_id, "Compound"] = name
                            peaks.loc[best_match_id, "Concentration"] = peaks.loc[best_match_id, "Integral"]*calibration["linreg_1"] + calibration["linreg_0"]
                    peaks.drop("delta_t", axis=1, inplace=True)
                    all_peaks = pd.concat([all_peaks, peaks])

                    ax = processed_chrom.plot(color="black")
                    fig = ax.get_figure()
                    self._customize_plot(ax, fig, chrom_name)
                    suffix = settings_filename.removeprefix(settings_prefix)
                    figname = chrom_name + str(suffix) + ".png"
                    fig.savefig(os.path.join(self.search_path, figname), dpi=600, bbox_inches="tight")
                except Exception as error:
                    # note: should be more specific in catching exception.
                    print(f"Encountered issue when processing '{file}':")
                    print(error)

            # save results
            if not all_peaks.empty:
                all_peaks["Processing"] = settings_filename
                suffix = settings_filename.removeprefix(settings_prefix)
                out_file = os.path.join(self.search_path, f"peaks{suffix}.csv")
                all_peaks.to_csv(out_file)
                print(f"Saved peaks in '{out_file}'.")
                all_peaks = all_peaks[all_peaks["Compound"] != ""]
                if all_compounds is None:
                    all_compounds = all_peaks
                else:
                    all_compounds = pd.concat([all_compounds, all_peaks], axis=0)

            out_file = os.path.join(self.search_path, f"compounds.csv")
            all_compounds.to_csv(out_file)
            print(f"Saved compounds in '{out_file}'.")

            # Restore dark/light mode
            self.appearance_mode = old_appearance_mode
            self.set_plot_colours()

            # show results
            self._setup_data_table(all_peaks)


        self.settings_file_path = original_settings_path
        self.analysis_settings = self.load_settings()

    @staticmethod
    def _add_scroll_list(master):
        """Creates a generic scrollable list frame vertically."""
        scrollable_list_frame = ctk.CTkScrollableFrame(master)
        scrollable_list_frame.pack(side='top', fill='both', expand=True)
        return scrollable_list_frame

    def _update_file_filter(self, event):
        """Called by file filter entry when enter is pressed."""
        self._update_file_list_in_files_frame()

    def _update_file_list_in_files_frame(self):
        """Updates the list of files in the specified directory."""
        if os.path.exists(self.search_path):
            self.clear_frame(self.file_frame)
            filtered_file_list = []
            file_filter = self._file_filter_entry.get()

            for file in os.listdir(self.search_path):
                if file.endswith(self.file_types):
                    if file_filter and file_filter not in file:
                        continue
                    filtered_file_list.append(file)

            # Sort files alphabetically
            filtered_file_list.sort()

            # Add sorted files to the UI
            self.filtered_file_list = []
            for file in filtered_file_list:
                self._add_file_selct_in_files_frame(file)

    def _add_file_selct_in_files_frame(self, file):
        """Adds a button for a file in the file list."""
        file_button = ctk.CTkButton(
            master=self.file_frame,
            text=file,
            fg_color="transparent",
            border_width=0,
            hover_color=("#D3D3D3", "#535353"),
            corner_radius=0,
            command=lambda: self.set_active_file(file),
            anchor="w"
        )
        file_button.pack(anchor='w', pady=1, padx=1)
        self.filtered_file_list.append(os.path.join(self.search_path, file))

    def set_active_file(self, file):
        """Sets the active file for analysis."""
        self.active_file = file
        if self.selected_sample:
            self.selected_sample.configure(text=self.active_file)

    def _add_settings_buttons_to_sett_frame(self, sett_frame):
        button_frame = ctk.CTkFrame(master=sett_frame)
        button_frame.pack(side='top')

        spacer_frame = ctk.CTkFrame(button_frame, height=15, fg_color="transparent", bg_color="transparent")
        spacer_frame.pack(side='bottom')

        save_button = ctk.CTkButton(
            master=button_frame,
            text="Save Settings",
            height=30,
            width=60,
            command=lambda: self.save_settings()
        )
        save_button.pack(side='left', pady=1, padx=10)

        process_button = ctk.CTkButton(
            master=button_frame,
            text="Process Data",
            height=30,
            width=60,
            command=lambda: self.process_chrom_data()
        )
        process_button.pack(side='right', pady=1, padx=10)

    def process_chrom_data(self):
        self.save_settings()
        analyser = Analyser()
        analyser.update_analysis_sett()
        processed_chrom = copy.deepcopy(self.chrom)
        processed_chrom = analyser.process_chrom(processed_chrom)
        ax = processed_chrom.plot(color=self.plot_label_colour)
        fig = ax.get_figure()
        self.plot_data(fig, ax)

        df = self.get_chrom_df(processed_chrom)
        self._setup_data_table(df)

    def _add_settings_entries(self, frame):
        """Adds entries for analysis settings."""
        settings_entries = [
            {'name': 'Min Wavelength:', 'key': "min_wavelength", 'min_val': 190},
            {'name': 'Max Wavelength:', 'key': "max_wavelength", 'max_val': 600},
            {'name': 'Min Peak Picking Time:', 'key': "min_elution_time"},
            {'name': 'Max Peak Picking Time:', 'key': "max_elution_time"},
            {'name': 'Baseline Model:', 'key': "baseline_model", 'val_list': ["flatfit", "asls", "arpls"]},
            {'name': 'Smoothing Penalty:', 'key': "baseline_smoothness"},
            {'name': 'Baseline Smoothing Filter:', 'key': 'baseline_smooth_filter', 'val_list': ['False', 'True']},
            {'name': 'Min Prominence:', 'key': 'min_prominence'},
            {'name': 'Min Rel Prominence:', 'key': 'min_rel_prominence', 'min_val': 0, 'max_val': 1},
            {'name': 'Peak Maxima:', 'key': 'peak_maxima_identification', 'val_list': ["max", "mean", "weighted_mean"]},
            {'name': 'Peak Split Threshold:', 'key': 'split_threshold', 'min_val': 0, 'max_val': 1},
            {'name': 'Max Comps Per Peak:', 'key': 'max_peak_comps', 'min_val': 1},
            {'name': 'Peak Model:', 'key': 'peak_model',
             'val_list': ["Bemg", "BiGaussian", "BiGaussianTailing", "FraserSuzuki"]},
            {'name': 'Expand Peak Borders:', 'key': 'expand_peak_boarders', 'val_list': ['True', 'False']},
            {'name': 'Peak Width Cutoff:', 'key': 'border_max_peak_cutoff', 'min_val': 0, 'max_val': 1},
            {'name': 'Min R2 For Deconv.:', 'key': 'explained_threshold', 'min_val': 0, 'max_val': 1},
            {'name': 'Max Peak Distance:', 'key': 'max_peak_distance'},
        ]

        for entry in settings_entries:
            self._add_entry(master=frame, **entry)

    def _add_entry(self, master, name, key, min_val=None, max_val=None, val_list=None):
        """Adds a single entry to the settings tab."""

        entry_frame = ctk.CTkFrame(master=master, bg_color='transparent', corner_radius=0)
        entry_frame.pack(side='top', fill='x')

        top_frame = ctk.CTkFrame(master=entry_frame, fg_color='transparent', height=15, corner_radius=0)
        top_frame.pack(side='top', fill='x')
        if max_val is not None:
            self._add_limit_label(top_frame, f"max: {max_val}", side='right')
        if min_val is not None:
            self._add_limit_label(top_frame, f"min: {min_val}", side='right')

        param_label = ctk.CTkLabel(master=entry_frame, text=name, font=ctk.CTkFont(size=13, weight='bold'),
                                   fg_color="transparent")
        param_label.pack(side='left', padx=10)

        if key in self.analysis_settings["analysis_settings"].keys():
            default_value = tk.StringVar(value=self.analysis_settings["analysis_settings"][key])
        else:
            default_value = tk.StringVar(value="")

        if val_list:
            entry = ctk.CTkOptionMenu(master=entry_frame, width=80, values=val_list)
        else:
            entry = ctk.CTkEntry(master=entry_frame, width=80, textvariable=default_value)

        entry.pack(side='right', padx=5)

        self.sett_entries[key] = entry

    @staticmethod
    def _add_limit_label(master, text, side):
        """Adds a label for min/max values."""
        label = ctk.CTkLabel(master=master, text=text, text_color=('#979da2', '#565b5e'), fg_color="transparent",
                             font=ctk.CTkFont(size=12), height=15)
        label.pack(side=side, padx=10)

    def save_settings(self):
        """Saves the current settings to a JSON file."""
        settings = {
            "analysis_settings": {
                "baseline_model": self.sett_entries["baseline_model"].get(),
                "baseline_smoothness": float(self.sett_entries["baseline_smoothness"].get()),
                "baseline_smooth_filter": self.sett_entries["baseline_smooth_filter"].get() == 'True',
                "min_rel_prominence": float(self.sett_entries["min_rel_prominence"].get()),
                "min_prominence": float(self.sett_entries["min_prominence"].get()),
                "border_max_peak_cutoff": float(self.sett_entries["border_max_peak_cutoff"].get()),
                "split_threshold": float(self.sett_entries["split_threshold"].get()),
                "explained_threshold": float(self.sett_entries["explained_threshold"].get()),
                "expand_peak_boarders": self.sett_entries["expand_peak_boarders"].get() == 'True',
                "peak_model": self.sett_entries["peak_model"].get(),
                "max_peak_comps": int(self.sett_entries["max_peak_comps"].get()),
                "max_peak_distance": float(self.sett_entries["max_peak_distance"].get()),
                "min_spectrum_correl": float(self.sett_entries.get("min_spectrum_correl", "0.99")),
                "min_elution_time": float(self.sett_entries["min_elution_time"].get()),
                "max_elution_time": float(self.sett_entries["max_elution_time"].get()),
                "peak_maxima_identification": self.sett_entries["peak_maxima_identification"].get(),
                "min_wavelength": float(self.sett_entries["min_wavelength"].get()),
                "max_wavelength": float(self.sett_entries["max_wavelength"].get()),
                "min_rel_integral": float(self.sett_entries.get("min_rel_integral", "0.01")),
                "relaxe_concs": self.sett_entries.get("relaxe_concs", "True") == 'True',
                "spectrum_time": float(self.sett_entries["spectrum_time"].get()),
                "__classname__": "ProcessingSettings"
            },
            "file_tags": self.analysis_settings["file_tags"],
        }

        with open(self.settings_file_path, 'w') as f:
            json.dump(settings, f, indent=4)

    def load_settings(self):
        """Loads settings from a JSON file."""
        if os.path.exists(self.settings_file_path):
            with open(self.settings_file_path, 'r', encoding='utf-8') as infile:
                settings = json.load(infile)
                return settings

    def _setup_visualisation_bar(self, master):
        """Creates the visualisation bar for viewing parameters."""
        visualisation_frame = ctk.CTkFrame(master=master, height=25, corner_radius=0, bg_color="transparent")
        visualisation_frame.pack(side='top', padx=0, pady=0, fill='x')

        self._add_label_and_entry(visualisation_frame, 'Min Viewing Time')
        self._add_label_and_entry(visualisation_frame, 'Max Viewing Time')

        update_button = ctk.CTkButton(visualisation_frame, width=75, text="Crop")
        update_button.pack(side='left', pady=5, padx=10)

    @staticmethod
    def _add_label_and_entry(master, label_text):
        """Adds a label and entry field to the visualisation bar."""
        label = ctk.CTkLabel(master, text=label_text, fg_color="transparent")
        label.pack(side='left', padx=10)
        entry = ctk.CTkEntry(master, width=80)
        entry.pack(side='left', padx=10)

    def _setup_info_frame(self):
        """Creates the info frame for displaying data information."""
        info_frame = ctk.CTkScrollableFrame(self, orientation="horizontal", height=120, corner_radius=5)
        info_frame.pack(side='bottom', padx=10, ipady=5, ipadx=5, fill='x')
        return info_frame

    def _setup_plot_frame(self):
        """Creates the frame for displaying plots."""

        plot_frame = ctk.CTkFrame(self)
        plot_frame.pack(side="right", fill='both', expand=True, padx=10, pady=10)
        self._setup_visualisation_bar(master=plot_frame)
        return plot_frame

    @staticmethod
    def clear_frame(frame):
        """Clears all widgets from a frame."""
        for widget in frame.winfo_children():
            widget.destroy()

    def get_chrom_df(self, chrom):
        """Returns a DataFrame of chromatogram data."""
        components = chrom.all_components()
        data = [
            {
                'Elution Time': round(chrom.time[component.elution_time], 3),
                'Integral': round(component.integral, 2)
            }
            for component in components
        ]
        return pd.DataFrame(data)

    def _setup_data_table(self, df=None):
        """Creates and displays a data table."""
        self.clear_frame(self.info_frame)
        if df is None:
            df = pd.DataFrame([{'Elution Time': 0, 'Integral': 0}])

        self.current_df = df  # Store the current DataFrame

        # Add the "Save as CSV" button
        save_button = ctk.CTkButton(
            master=self.info_frame,
            text="Save as CSV",
            command=self.save_dataframe
        )
        save_button.pack(anchor='w', padx=2, pady=2)

        df_table = CTkTable(master=self.info_frame, dataframe=df)
        df_table.pack(anchor='w', fill='both', expand=True, padx=10, pady=10)



    def save_dataframe(self):
        """Saves the current DataFrame to a CSV file."""
        if hasattr(self, 'current_df') and self.current_df is not None:
            file_path = filedialog.asksaveasfilename(
                defaultextension=".csv",
                filetypes=[("CSV files", "*.csv"), ("All files", "*.*")]
            )
            if file_path:
                try:
                    df = self.current_df.T
                    df.to_csv(file_path, index=False)
                    messagebox.showinfo("Save Successful", f"DataFrame saved to {file_path}")
                except Exception as e:
                    messagebox.showerror("Save Failed", f"An error occurred: {e}")
        else:
            messagebox.showwarning("No Data", "There is no DataFrame to save.")

    def get_default_chrom(self):
        df = pd.read_csv(r"C:\Users\obayley\Documents\GitHub_Repositries\UPLC_Data_Analyser\DummySpectra.csv")
        return df

    def get_chrom_data(self, filepath):
        """Retrieves chromatogram data for analysis."""
        analyser = Analyser()
        chrom = analyser.get_chrom(filepath)
        return chrom

    def plot_data(self, fig, ax):
        """Plots the chromatogram data."""

        if self.active_file is None:
            name = "Chromatogram"
        else:
            name = self.active_file

        sns.set_theme(style="ticks")
        self._customize_plot(ax, fig, name)

        # If a canvas already exists, destroy it
        if hasattr(self, 'canvas'):
            self.canvas.get_tk_widget().destroy()
            self.toolbar.destroy()

        self.canvas = FigureCanvasTkAgg(fig, master=self.plot_frame)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill='both', expand=True)

        self.toolbar = NavigationToolbar2Tk(self.canvas, self.plot_frame)
        self.toolbar.update()
        self.toolbar.pack(side="bottom")

    def _customize_plot(self, ax, fig, title):
        """Customizes the plot appearance."""

        ax.set_title(title, color=self.plot_label_colour, fontsize=11)
        ax.set_xlabel("Elution Time (min)", color=self.plot_label_colour, fontsize=9)
        ax.set_ylabel("Absorbance", color=self.plot_label_colour, fontsize=9)
        ax.tick_params(axis='x', colors=self.plot_label_colour)
        ax.tick_params(axis='y', colors=self.plot_label_colour)

        fig.patch.set_facecolor(self.plot_facecolour)
        ax.set_facecolor(self.plot_facecolour)
        for spine in ax.spines.values():
            spine.set_edgecolor(self.plot_label_colour)
        sns.despine()

        fig.subplots_adjust(left=0.06, right=0.98, top=0.95, bottom=0.09)

    def browse_file(self):
        """Opens a file dialog to browse for a directory."""
        dir_path = filedialog.askdirectory()
        if dir_path:
            self.search_path = dir_path
            self._file_entry.configure(text=dir_path)
            self._update_file_list_in_files_frame()


# ----------------------------------------------------------------------------------

class CTkTable(ctk.CTkFrame):
    """A class for creating a table using CustomTKinter from a pandas DataFrame."""

    def __init__(self, master, dataframe, *args, **kwargs):
        super().__init__(master, *args, **kwargs)
        self.dataframe = dataframe.T  # Transpose the DataFrame
        self._create_table()

    def _create_table(self):
        """Creates and packs the table into the master frame."""
        row_height = 8
        column_width = 110
        corner_radius = 2
        border_width = 6
        border_color = 'black'
        index_font = ctk.CTkFont(family="Helvetica", size=12, weight="bold")
        data_font = ctk.CTkFont(family="Helvetica", size=12, weight="normal")

        for j, (index, row) in enumerate(self.dataframe.iterrows()):
            self._add_index_cell(j, index, column_width, row_height, index_font, border_width, border_color,
                                 corner_radius)
            for i, value in enumerate(row):
                self._add_data_cell(j, i, value, column_width, row_height, data_font, border_width, border_color,
                                    corner_radius)

    # TODO Change to have only an add cell method and edit the calls apropriately to include colour and correct column
    def _add_index_cell(self, row_index, index, width, height, font, border_width, border_color, corner_radius):
        """Adds an index cell to the table."""
        frame = ctk.CTkFrame(self, border_width=border_width, border_color=border_color, corner_radius=corner_radius,
                             fg_color='#333333')
        frame.grid(row=row_index, column=0, sticky="nsew")
        label = ctk.CTkTextbox(frame, width=width, height=height, font=font, text_color='white', fg_color="transparent",
                               border_width=0)
        label.insert("0.0", str(index))
        label.configure(state="disabled")
        label.pack(fill="both", expand=True, padx=3, pady=1)

    def _add_data_cell(self, row_index, col_index, value, width, height, font, border_width, border_color,
                       corner_radius):
        """Adds a data cell to the table."""
        frame = ctk.CTkFrame(self, border_width=border_width, border_color=border_color, corner_radius=corner_radius,
                             fg_color="transparent")
        frame.grid(row=row_index, column=col_index + 1, sticky="nsew")
        label = ctk.CTkTextbox(frame, width=width, height=height, font=font, text_color='white', fg_color="transparent",
                               border_width=0)
        label.insert("0.0", str(value))
        label.configure(state="disabled")
        label.pack(fill="both", expand=True, padx=1, pady=1)


# ----------------------------------------------------------------------------------

if __name__ == "__main__":
    app = ChromatogramAnalyzerGUI()
    app.mainloop()
