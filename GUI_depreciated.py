#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Author: O. Bayley
Description: *Brief script description*.
"""
import os
import json
from pathlib import Path
from ct_components.ct_analyser_simple import Analyser
from tkinter import filedialog
import customtkinter as ctk
import tkinter as tk
import pandas as pd
import seaborn as sns
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk


class CTKTable(ctk.CTkFrame):
    """ CustomTKinter has no table object. 'CTKTable' Class creates a table from a pandas dataframe """

    def __init__(self, master, dataframe, *args, **kwargs):
        super().__init__(master, *args, **kwargs)
        self.dataframe = dataframe.T  # Transpose the DataFrame
        self.create_table()

    def create_table(self):
        """Makes and packs the table to the master"""
        # Set parameters
        row_height = 8
        column_width = 90
        corner_radius = 2
        border_width = 6
        border_color = 'black'
        index_font = ctk.CTkFont(family="Helvetica", size=12, weight="bold")
        data_font = ctk.CTkFont(family="Helvetica", size=12, weight="normal")

        for j, (index, row) in enumerate(self.dataframe.iterrows()):
            # Create frame for index label
            index_frame = ctk.CTkFrame(
                master=self,
                border_width=border_width,
                border_color=border_color,
                corner_radius=corner_radius,
                fg_color='#333333'
            )
            index_frame.grid(row=j, column=0, padx=0, pady=0, sticky="nsew")
            # Add index label
            index_label = ctk.CTkTextbox(master=index_frame,
                                         width=column_width,
                                         height=row_height,
                                         font=index_font,
                                         text_color='white',
                                         fg_color="transparent",
                                         border_width=0
                                         )
            index_label.insert("0.0", str(index))
            index_label.configure(state="disabled")
            index_label.pack(fill="both", expand=True, padx=3, pady=1)

            for i, value in enumerate(row):
                # Create frame for each cell
                cell_frame = ctk.CTkFrame(
                    master=self,
                    border_width=border_width,
                    border_color=border_color,
                    corner_radius=corner_radius,
                    fg_color="transparent"
                )
                cell_frame.grid(row=j, column=i + 1, padx=0, pady=0, sticky="nsew")

                # Add data label to the frame
                cell_label = ctk.CTkTextbox(master=cell_frame,
                                            width=column_width,
                                            height=row_height,
                                            font=data_font,
                                            text_color='white',
                                            fg_color="transparent",
                                            border_width=0
                                            )
                cell_label.insert("0.0", str(value))
                cell_label.configure(state="disabled")
                cell_label.pack(fill="both", expand=True, padx=1, pady=1)


class ChromatogramAnalyzerGUI(ctk.CTk):
    def __init__(self):
        super().__init__()
        self.active_file = None
        self.search_path = r"C:\Users\obayley\Documents\UPLCMS_Data\FGT_Sequence_30-7-24.rslt"
        self.sett_entries = {}
        self.analysis_settings = None
        self.settings_file_path = os.path.join(os.path.dirname(__file__), 'settings_files', 'analysis_settings.json')
        self.load_settings()
        self.make_window()
        self.make_search_bar()
        self.sett_tab, self.file_tab = self.make_tabs()
        self.add_file_search()
        self.scroll_file_list_frame = self.add_scroll_list(self.file_tab)
        self.scroll_sett_list_frame = self.add_scroll_list(self.sett_tab)
        self.update_file_list()
        self.add_settings_entries()
        self.make_visualisation_bar()
        self.info_frame = self.make_info_frame()
        self.plot_frame = self.make_plot_frame()
        self.chrom = self.get_chrom_data()
        self.plot_data()
        self.make_data_table(self.get_chrom_df())

    # -----------------------------
    def make_window(self):
        # App Window Settings
        ctk.set_appearance_mode("dark")  # Modes: system (default), light, dark
        ctk.set_default_color_theme("blue")  # Themes: blue (default), dark-blue, green
        self.title("Chromatogram Analyzer")
        self.geometry("1000x700")

    def make_search_bar(self):
        dir_search_frame = ctk.CTkFrame(
            master=self,
            height=25,
            corner_radius=0
        )
        dir_search_frame.pack(side='top', pady=5, ipadx=25, fill='x')

        # File selection
        file_label = ctk.CTkLabel(dir_search_frame, text="UPLC Data Dir:")
        file_label.pack(side='left', pady=5, padx=10)

        file_entry = ctk.CTkEntry(dir_search_frame, width=400, placeholder_text=self.search_path, state="disabled")
        file_entry.pack(side='left', pady=5, padx=10)

        browse_button = ctk.CTkButton(dir_search_frame, width=75, text="Browse", command=self.browse_file)
        browse_button.pack(side='left', pady=5, padx=10)

    def make_tabs(self):
        panel_width = 350
        tabview = ctk.CTkTabview(master=self, corner_radius=2, width=panel_width)
        tabview.pack(side='right', fill='y')
        sett_tab = tabview.add("Settings")
        file_tab = tabview.add("Files")
        tabview.set("Settings")  # Default tab
        return sett_tab, file_tab

    def add_file_search(self):
        filter_frame = ctk.CTkFrame(self.file_tab)
        filter_frame.pack(side='top')
        file_filter = ctk.CTkLabel(filter_frame, text="Filter File Names:")
        file_filter.pack(side='left', fill='x', pady=5, padx=10)
        file_filter = ctk.CTkEntry(filter_frame)
        file_filter.pack(side='left', fill='x', pady=5, padx=10)

    def add_scroll_list(self, master):
        scrollable_list_frame = ctk.CTkScrollableFrame(master)
        scrollable_list_frame.pack(side='top', fill='both', expand=True)
        return scrollable_list_frame

    def update_file_list(self):
        if os.path.exists(self.search_path):
            self.clear_frame(self.scroll_file_list_frame)
            for file in next(os.walk(self.search_path))[2]:
                if file.endswith('.dx'):
                    file_name = ctk.CTkButton(
                        master=self.scroll_file_list_frame,
                        text=file,
                        fg_color="transparent",
                        border_width=0,
                        hover_color=("#D3D3D3", "#535353"),
                        corner_radius=0,
                        command=(self.set_active_file(file))
                    )
                    file_name.pack(anchor='nw', pady=1, padx=1, expand=True)

    def set_active_file(self, file):
        self.active_file = file

    def add_settings_entries(self):

        self.add_entry(name='Min Wavelength:', sett_name='min_wavelength', min_val=190)
        self.add_entry(name='Max Wavelength:', sett_name='max_wavelength', max_val=600)

        self.add_entry(name='Min Peak Picking Time:', sett_name='min_elution_time')
        self.add_entry(name='Max Peak Picking Time:', sett_name='max_elution_time')

        baseline_models = ["flatfit", "asls", "arpls"]
        self.add_entry(name='Baseline Model:', sett_name='baseline_model', val_list=baseline_models)
        self.add_entry(name='Smoothing Penalty:', sett_name='baseline_smoothness')
        self.add_entry(name='Baseline Smoothing Filter:', sett_name='baseline_smooth_filter',
                       val_list=['False', 'True'])

        self.add_entry(name='Min Prominence:', sett_name='min_prominence')
        self.add_entry(name='Min Rel Prominence:', sett_name='min_rel_prominence', min_val=0, max_val=1)

        peak_max_select_type = ["max", "mean", "weighted_mean"]
        self.add_entry(name='Peak Maxima:', sett_name='peak_maxima_identification', val_list=peak_max_select_type)
        self.add_entry(name='Peak Split Threshold:', sett_name='split_threshold', min_val=0, max_val=1)
        self.add_entry(name='Max Comps Per Peak:', sett_name='max_peak_comps', min_val=1)
        peak_models = ["Bemg", "BiGaussian", "BiGaussianTailing", "FraiserSuzuki"]
        self.add_entry(name='Peak Model:', sett_name='peak_model', val_list=peak_models)

        self.add_entry(name='Expand Peak Borders:', sett_name='expand_peak_boarders', val_list=['True', 'False'])
        self.add_entry(name='Peak Width Cutoff:', sett_name='border_max_peak_cutoff', min_val=0, max_val=1)
        self.add_entry(name='Min R2 For Deconv.:', sett_name='explained_threshold', min_val=0, max_val=1)
        self.add_entry(name='Max Peak Distance:', sett_name='max_peak_distance')

    def add_entry(self, name, sett_name, master=None, min_val=None, max_val=None, val_list=None):
        if master is None:
            master = self.scroll_sett_list_frame
        # Parameters
        gap_between_boxes = 15
        small_font = ctk.CTkFont(size=12)
        label_font = ctk.CTkFont(size=13, weight='bold')

        # Make frames
        entry_frame = ctk.CTkFrame(
            master=master,
            bg_color='transparent',
            corner_radius=0
        )
        entry_frame.pack(side='top', fill='x')
        top_frame = ctk.CTkFrame(
            master=entry_frame,
            fg_color='transparent',
            height=gap_between_boxes,
            corner_radius=0
        )
        top_frame.pack(side='top', fill='x', pady=0)

        # Add min and max values if given
        if max_val is not None:
            max_label = ctk.CTkLabel(master=top_frame,
                                     text=f"max: {max_val}",
                                     text_color=('#979da2', '#565b5e'),
                                     fg_color="transparent",
                                     font=small_font,
                                     height=gap_between_boxes
                                     )
            max_label.pack(side='right', padx=10, pady=0)

        if min_val is not None:
            min_label = ctk.CTkLabel(master=top_frame,
                                     text=f"min: {min_val}",
                                     text_color=('#979da2', '#565b5e'),
                                     fg_color="transparent",
                                     font=small_font,
                                     height=gap_between_boxes
                                     )
            min_label.pack(side='right', padx=10, pady=0)

        # Add Parameter info
        param_label = ctk.CTkLabel(master=entry_frame, text=name, font=label_font, fg_color="transparent")
        param_label.pack(side='left', padx=10, pady=0)

        default_value = None
        if sett_name in self.analysis_settings.keys():
            default_value = tk.StringVar(master=entry_frame, value=self.analysis_settings.get(sett_name))

        if val_list is None:
            entry = ctk.CTkEntry(master=entry_frame, width=80, textvariable=default_value)
        else:
            entry = ctk.CTkOptionMenu(master=entry_frame, width=80, values=val_list)
        entry.pack(side='right', padx=5)

        self.sett_entries[sett_name] = entry

    def save_settings(self):
        settings = {}
        for name, entry in self.sett_entries.items():
            if isinstance(entry, ctk.CTkEntry):
                settings[name] = entry.get()
            elif isinstance(entry, ctk.CTkOptionMenu):
                settings[name] = entry.get()
        with open(self.settings_file_path, 'w') as f:
            json.dump(settings, f)

    def load_settings(self):
        if Path(self.settings_file_path).exists():
            with open(self.settings_file_path, mode='r', encoding='utf-8') as infile:
                settings = json.load(infile)
                self.analysis_settings = settings.get("analysis_settings")

    def make_visualisation_bar(self):
        visualisation_frame = ctk.CTkFrame(
            master=self,
            height=25,
            corner_radius=0
        )
        visualisation_frame.pack(side='top', padx=10, pady=0, fill='x')

        param_label = ctk.CTkLabel(master=visualisation_frame, text='Min Viewing Time', fg_color="transparent")
        param_label.pack(side='left', padx=10, pady=0)
        entry = ctk.CTkEntry(master=visualisation_frame)
        entry.pack(side='left', padx=10, pady=0)
        param_label = ctk.CTkLabel(master=visualisation_frame, text='Max Viewing Time', fg_color="transparent")
        param_label.pack(side='left', padx=10, pady=0)
        entry = ctk.CTkEntry(master=visualisation_frame)
        entry.pack(side='left', padx=10, pady=0)
        update_button = ctk.CTkButton(visualisation_frame, width=75, text="Update")
        update_button.pack(side='left', pady=5, padx=10)

    def make_info_frame(self):
        # Data info frame
        info_chrom_frame = ctk.CTkScrollableFrame(
            master=self,
            orientation="horizontal",
            height=85,
            corner_radius=5
        )
        info_chrom_frame.pack(side='bottom', padx=10, ipady=5, ipadx=5, fill='x')
        return info_chrom_frame

    @staticmethod
    def clear_frame(frame):
        for widget in frame.winfo_children():
            widget.destroy()

    @staticmethod
    def get_dummy_data():
        # Sample DataFrame
        data = {
            'Elution Time': [1, 2, 3, 4, 5],
            'Integral': [6, 7, 8, 9, 10]
        }
        df = pd.DataFrame(data)
        return df

    def get_chrom_df(self):
        components = self.chrom.all_components()
        data = []
        for component in components:
            elut_time_index = component.elution_time
            elut_time = self.chrom.time[elut_time_index]
            integral = component.integral

            data.append({
                'Elution Time': round(elut_time, 2),
                'Integral': round(integral, 0)
            })
        df = pd.DataFrame(data)
        return df

    def make_data_table(self, df):
        # Data Frame Table
        df_table = CTKTable(master=self.info_frame, dataframe=df)
        df_table.pack(anchor='w', fill='both', expand=True, padx=10, pady=10)

    def make_plot_frame(self):
        # Plot Frame
        plot_frame = ctk.CTkFrame(self)
        plot_frame.pack(side="right", fill='both', expand=True, padx=10, pady=10)
        return plot_frame

    def get_chrom_data(self):
        filepath = r"C:\Users\obayley\Documents\Project_Notes\SuFEX\Early_Results\Merve - NN_10_02.dx"
        analyser = Analyser()
        chrom = analyser.run_analysis(filepath)
        return chrom

    def plot_data(self):
        # Set Seaborn dark theme
        sns.set_theme(style="ticks")
        name = "Chromatogram"

        ax = self.chrom.plot(color="white")
        # Create a figure and use the provided axis
        fig = ax.get_figure()

        ax.set_title(name, color="white", fontsize=18)
        ax.set_xlabel("Elution Time (min)", color="white", fontsize=16)
        ax.set_ylabel("Absorbance", color="white", fontsize=16)
        ax.tick_params(axis='x', colors='white')
        ax.tick_params(axis='y', colors='white')

        # Set figure facecolor to match the dark theme
        fig.patch.set_facecolor('#2e2e2e')
        ax.set_facecolor('#2e2e2e')
        for spine in ax.spines.values():
            spine.set_edgecolor('white')
        sns.despine()

        # Create a FigureCanvasTkAgg object
        canvas = FigureCanvasTkAgg(fig, master=self.plot_frame)
        canvas.draw()

        # Get the canvas widget and pack it into the frame
        canvas.get_tk_widget().pack(fill='both', expand=True)

        # Add the Matplotlib toolbar for zooming and panning
        toolbar = NavigationToolbar2Tk(canvas, self.plot_frame)
        toolbar.update()
        toolbar.pack(side="bottom")

    def browse_file(self):
        dir_path = filedialog.askdirectory()
        self.search_path = dir_path
        self.update_file_list()


if __name__ == "__main__":
    app = ChromatogramAnalyzerGUI()
    app.mainloop()
