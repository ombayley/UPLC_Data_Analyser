#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Author: O. Bayley
Description: Script to bulk assign the UPLC data based on a given calibration file and a run log list.

The program is designed to work by loading in the UPLC chromatograms, processing the chromatograms,
and then extracting the data to a pd.DataFrame. This DataFrame is cross-referenced against a calibration
df to assign compound IDs based on retention time. To filter the calibration data, a run log generated
by the run procedure can also be used to limit the allowed compound identification.

"""
import logging
import os
import json
import pandas as pd
from datetime import datetime
from typing import List, Dict, Any, Optional
from ct_components.mocca2 import ProcessingSettings, Chromatogram


class BatchProcessor:
    """Class to handle batch data processing and exporting"""

    def __init__(self):
        """Load in params"""
        # Set up logging
        self.log_file = None
        self.setup_logging()

        # Create Class Vars
        self.analysis_settings: Dict[str, Any] = {}
        self.sample_path_list: List[str] = []
        self.bkg_path_list: List[str] = []
        self.run_log: Optional[List[Dict[str, Any]]] = None
        self.calibration_data_df: Optional[pd.DataFrame] = None
        self.chrom_list: List[Chromatogram] = []
        self.processed_chrom_list: List[Chromatogram] = []

    # --------------------

    def main_process(self):
        """Main procedure for running the batch processing and compound assignment"""
        # Set paths
        results_dirpath: str = r"C:\Users\mvanzel\Documents\Projects\1. Polymers - flow\Fumehood_data\SEC\Scale_up_PS_funct.rslt"
        # runlog_file_path: str = r"\\fnwi-s0.science.uva.nl\hims-nrg-robochem\lcms_data\FGT\RunLog_16-43-48_12-11-2024.json"
        # calibration_csv_file_path: str = r"\\fnwi-s0.science.uva.nl\hims-nrg-robochem\lcms_data\FGT\FGT_calibration.csv"
        save_dir: str = r"C:\Users\mvanzel\Documents\Projects\1. Polymers - flow\Fumehood_data\SEC"
        # save_path: str = os.path.join(save_path, "run_summary.csv")

        # Update all the necessary clas vars
        self.update_analysis_settings()
        self.update_data_file_lists(results_dirpath)
        # self.update_runlong_dict(runlog_file_path)
        # self.update_calibraton_data_df(calibration_csv_file_path)

        # Load Chroms
        self.log_file.info("Loading Chromatograms")
        self.load_all_chromatograms()

        # Process Chromatograms
        self.log_file.info("Processing Spectra")
        self.process_all_chroms()
        self.log_file.info("Processing Complete")

        # # Assign
        # self.log_file.info("Assigning Data")
        # assigned_data_df = self.assign_all_chroms()

        # Convert data back to csv
        self.log_file.info("Converting data back to csv")
        df_list = self.convert_data_back_to_df()
        self.log_file.info("Data converted back to csv")

        # Save
        self.log_file.info("Saving data")
        # self.save_df_data(save_path, assigned_data_df)

        for i, df in enumerate(df_list):
            # use sample filename
            chrom = self.processed_chrom_list[i]
            sample_name = os.path.splitext(
                os.path.basename(chrom.sample_path)
            )[0]

            save_file = os.path.join(
                save_dir,
                f"{sample_name}.csv"
            )

            df.to_csv(save_file, index=False)

        self.log_file.info("Data saved")

    def convert_data_back_to_df(self) -> List[pd.DataFrame]:
        """
        Convert processed chromatograms into a list of dataframes.

        Each dataframe contains:
        - time
        - absorbance

        Absorbance is the combined signal from the already
        extracted wavelength range.
        """

        dataframe_list = []

        for idx, chromatogram in enumerate(self.processed_chrom_list):
            time = chromatogram.time
            data = chromatogram.data

            # data shape = (n_wavelengths, n_timepoints)
            # collapse wavelength dimension
            absorbance = data.mean(axis=0)
            # alternatively:
            # absorbance = data.sum(axis=0)

            df = pd.DataFrame({
                "time": time,
                "absorbance": absorbance
            })

            dataframe_list.append(df)

        return dataframe_list

    def main_calibrate(self):
        # Set paths
        results_dirpath: str = r"\\fnwi-s0.science.uva.nl\hims-nrg-robochem\lcms_data\FGT\Calibration"
        save_path: str = r"\\fnwi-s0.science.uva.nl\hims-nrg-robochem\lcms_data\FGT\Calibration"
        save_path: str = os.path.join(save_path, "calibration.csv")

        # Update all the necessary clas vars
        self.log_file.info("Loading Settings")
        self.update_analysis_settings()
        self.log_file.info("Updating file lists")
        self.update_data_file_lists(results_dirpath)

        # Load Chroms
        self.log_file.info("Loading Chromatograms")
        self.load_all_chromatograms()

        # Process Chromatograms
        self.log_file.info("Processing Spectra")
        self.process_all_chroms()
        self.log_file.info("Processing Complete")

        # Make calibration df
        self.log_file.info("Creating Calibration df")
        calib_df = self.create_calibration_df()

        # Save
        self.log_file.info("Saving df")
        self.save_df_data(save_path, calib_df)

    def setup_logging(self) -> None:
        """
        Sets up basic logging to file
        """
        date_str = datetime.now().strftime("%Y-%m-%d--%H-%M-%S")
        self.log_file = logging
        self.log_file.basicConfig(level=logging.DEBUG,
                                  datefmt='%Y-%m-%d %H:%M:%S',
                                  format='%(asctime)s %(message)s',
                                  filename=f"BatchProcessor_{date_str}.log",
                                  filemode='w')

    def update_analysis_settings(self) -> None:
        """
        Loads in the information from the analysis_settings.json file
        Returns:
            Dict: of settings parameters
        """
        try:
            project_dir = os.path.dirname(os.path.dirname(__file__))
            settings_json_path = os.path.join(project_dir, 'settings_files', 'analysis_settings.json')
            with open(settings_json_path, mode='r', encoding='utf-8') as infile:
                logging.info("loaded analysis settings from json")
                settings = json.load(infile)
            self.analysis_settings = settings
        except (FileNotFoundError, PermissionError, json.JSONDecodeError) as error:
            self.log_file.error(f"Error: {error}")
            raise

    def update_data_file_lists(self, results_dirpath) -> None:
        """
        Gets a list of all files in the given directory path
        Params:
            dirpath: str specifying the path to the .rslt dir
        Returns:
            List of file names
        """
        # Catch no path error
        if not os.path.exists(results_dirpath):
            self.log_file(f"No Existing Path: {results_dirpath}")
            return

        # Set search tags
        file_type = self.analysis_settings["file_tags"]["data_file_type"]
        sample_name = self.analysis_settings["file_tags"]["sample_tag"]
        background_name = self.analysis_settings["file_tags"]["bkg_tag"]

        # Iterate through the files and add to the relevant class var
        self.log_file.info(f"Searching: {results_dirpath}")
        for file in os.listdir(results_dirpath):
            # Add Sample files to sample list
            if file.endswith(file_type) and sample_name in file.lower():
                self.sample_path_list.append(os.path.join(results_dirpath, file))
            # Add files for backgrounds to bkg list
            if file.endswith(file_type) and background_name in file.lower():
                self.bkg_path_list.append(os.path.join(results_dirpath, file))

        self.log_file.info(f"Identified samples: {self.sample_path_list}")

    def update_runlong_dict(self, runlog_file_path) -> None:
        """
        Get the run log containing information about the run
        """
        # Ensure path exists
        if not os.path.exists(runlog_file_path):
            self.log_file.info(f"No valid path found at: {runlog_file_path}")
            return

        # Open JSON file
        with open(runlog_file_path, 'r', encoding='utf-8') as infile:
            run_log = json.load(infile)

        # Remove all non-reagent name info
        self.log_file.info(f"Raw run-log data: {run_log}")
        run_log = self.filter_runlong_dict(run_log)
        self.log_file.info(f"Filtered run-log data: {run_log}")

        # Update class var
        self.run_log = run_log
        self.log_file.info(f"class var run-log updated to: {self.run_log}")

    @staticmethod
    def filter_runlong_dict(run_log_dict_list) -> List[Dict[str, Any]]:
        """
        Filter the run log to get only a list of compound names and the file name
        """
        filtered_run_log_list = []
        for sub_dict in run_log_dict_list:
            reagent_list = []
            chemical_info_list = sub_dict["run_conditions"]["reag_list"]
            for item in chemical_info_list:
                if type(item) is str:
                    reagent_list.append(item)
            file_name = os.path.basename(sub_dict["file"])
            filtered_run_log_list.append({"file": file_name, "reagents": reagent_list})

        return filtered_run_log_list

    def update_calibraton_data_df(self, calibration_csv_file_path) -> None:
        """
        Read the excell file containing the calibration info.
        This file contains the sample name, expected retention time and the integral for the given concentration
        NOTE: the integral for calibration is dependent on the wavelength of analysis!
        """
        # Ensure path exists
        if not os.path.exists(calibration_csv_file_path):
            self.log_file.info(f"No valid path found at: {calibration_csv_file_path}")
            return

        # Open the calibration csv as a pd.DataFrame
        calibration_df = pd.read_csv(calibration_csv_file_path)
        self.calibration_data_df = calibration_df

    def load_all_chromatograms(self) -> None:
        """
        Loads in the chromatograms corresponding to the files in the filtered file list
        """

        for i, sample_path in enumerate(self.sample_path_list):
            try:
                bkg_path = self.bkg_path_list[0]  # can set index 0 or find the closest ct time
                smpl_chromatogram = Chromatogram(sample=sample_path, blank=bkg_path, name=i)
                self.chrom_list.append(smpl_chromatogram)
            except Exception as e:
                self.log_file.info(f"Error loading chromatogram at: {sample_path} due to error: {e}")

        message = f"Loaded: {len(self.chrom_list)} chromatograms"
        print(message)
        self.log_file.info(message)

    def process_all_chroms(self) -> None:
        """
        Process all chromatograms in the list of chroms
        """
        settings = self.get_settings_obj()
        for chrom in self.chrom_list:
            try:
                proc_chrom = self.process_single_chromatogram(chrom, settings)
                self.processed_chrom_list.append(proc_chrom)
                print(f"Processed chromatogram: {len(self.processed_chrom_list)}")
            except Exception as e:
                self.log_file.info(f"Error processing chromatogram at: {chrom.sample_path} due to error: {e}")

        self.log_file.info(f"Processed: {len(self.processed_chrom_list)} chromatograms")

    @staticmethod
    def process_single_chromatogram(chrom, settings_obj) -> Chromatogram:
        """
        Process a single chromatogram
        Param:
            chrom ()
        """
        chrom.extract_wavelength(
            min_wavelength=settings_obj.min_wavelength,
            max_wavelength=settings_obj.max_wavelength,
            inplace=True
        )

        chrom = chrom.correct_baseline(
            method=settings_obj.baseline_model,
            smoothness=settings_obj.baseline_smoothness
        )

        chrom = chrom.find_peaks(
            contraction="max",
            min_rel_height=settings_obj.min_rel_prominence,
            min_height=settings_obj.min_prominence,
            width_at=settings_obj.border_max_peak_cutoff,
            split_threshold=settings_obj.split_threshold,
            expand_borders=True,
            merge_overlapping=True,
            min_elution_time=settings_obj.min_elution_time,
            max_elution_time=settings_obj.max_elution_time
        )

        chrom = chrom.deconvolve_peaks(
            model=settings_obj.peak_model,
            min_r2=settings_obj.explained_threshold,
            relaxe_concs=settings_obj.relaxe_concs,
            max_comps=settings_obj.max_peak_comps
        )

        return chrom

    def get_settings_obj(self) -> ProcessingSettings:
        """
        Converts the analysis settings dictionary to the ProcessingSettings object needed for chromatogram processing
        Returns:
            ProcessingSettings: the settings object for processing the chroms
        """
        try:
            sett_dict = self.analysis_settings["analysis_settings"]
            sett_obj = ProcessingSettings.from_dict(sett_dict)
            self.log_file.info(f"settings object created from analysis json")
            return sett_obj
        except Exception as error:
            self.log_file.error(f"Error: {error}")
            raise error

    def assign_all_chroms(self) -> pd.DataFrame:
        """
        Assigns a matching compound name and calibration factor, if known, to all processed chromatograms
        Returns:
            pd.DataFrame: of elution time and integral of all processed chrom peaks with corresponding assignments
        """
        all_peaks = pd.DataFrame()
        for chrom in self.processed_chrom_list:
            try:
                assigned_df = self.assign_single_chrom_data(chrom)
                all_peaks = pd.concat([all_peaks, assigned_df])
            except Exception as e:
                self.log_file.info(f" Error arose when assigning data in file: {chrom.sample_path} due to: {e}")
        return all_peaks

    def assign_single_chrom_data(self, chrom) -> pd.DataFrame:
        """
        Assigns the peaks of a given chrom to calibrated compound
        """
        # Retrieve pre req info from chrom
        chrom_df = self.get_chrom_df(chrom)
        chrom_sample_name = os.path.basename(chrom.sample_path)

        # Get reagent list from run log
        allowed_reagents = []
        for log in self.run_log:
            if log["file"] == chrom_sample_name:
                self.log_file.info(f"Reading logfile entry {log} for sample: {chrom_sample_name}")
                allowed_reagents = log['reagents']
                allowed_reagents.append("product")
                allowed_reagents.append("istd")

        # Compare the elution_time of the chrom_df to the calibration data elution_time and assign
        tolerance = 0.05
        chrom_df["file"] = ''
        chrom_df['compound'] = ''
        chrom_df['calibration'] = ''
        chrom_df['concentration'] = ''
        for i, measured_time in enumerate(chrom_df["elution_time"]):
            chrom_df.loc[i, "file"] = chrom_sample_name
            for j, calibrated_time in enumerate(self.calibration_data_df["elution_time"]):
                self.log_file.info(f"ITERATION - measured_time:{measured_time}; calibrated_time{calibrated_time}")
                min_t = float(calibrated_time) - tolerance
                max_t = float(calibrated_time) + tolerance
                if min_t <= float(measured_time) <= max_t and self.calibration_data_df["compound"][j] in allowed_reagents:
                    cmpd = self.calibration_data_df["compound"][j]
                    self.log_file.info(f"FOUND - {cmpd}")
                    chrom_df.loc[i, "compound"] = cmpd
                    calib_conc = self.calibration_data_df["concentration"][j]
                    calib_int = self.calibration_data_df["integral"][j]
                    if calib_conc and calib_int:
                        cal = calib_conc / calib_int
                        chrom_df.loc[i, "calibration"] = cal
                        chrom_df.loc[i, "concentration"] = cal * chrom_df["integral"][i]

        return chrom_df

    def get_chrom_df(self, chrom) -> pd.DataFrame:
        """
        Creates a pd.DataFrame from the given chromatogram which contains the elution_time and integral of every peak
        Parameters:
            chrom (Chromatogram): a processed chromatogram object
        :return:
        """
        components = chrom.all_components()
        chrom_data = []
        for component in components:
            if component.elution_time and component.integral:
                chrom_data.append(
                    {'elution_time': round(chrom.time[component.elution_time], 3),
                     'integral': round(component.integral, 2)}
                )
            else:
                self.log_file.info(f"Comonent: {component} is missing 'elution_time' or 'integral'")
        return pd.DataFrame(chrom_data)

    def save_df_data(self, save_path, df) -> None:
        """
        Saves all of the data to a csv file
        """
        if not df.empty:
            df.to_csv(save_path)
            print(f"Saved results in '{save_path}'.")
            self.log_file.info(f"Saved results in '{save_path}'.")

    def create_calibration_df(self):
        """Makes the majority of the calibration df (compound concentrations must be added by the user)"""
        calibration_peaks = pd.DataFrame()
        istd_rt = 2.74
        tol =0.05
        for i, chrom in enumerate(self.processed_chrom_list):
            components = chrom.all_components()
            chrom_data = []
            int_list = [component.integral for component in components if not istd_rt - tol <= chrom.time[component.elution_time] <= istd_rt + tol]
            if int_list:
                max_int = max(int_list)
            for component in components:
                if component.elution_time and component.integral:
                    if istd_rt - tol <= chrom.time[component.elution_time] <= istd_rt + tol:
                        continue  # Skip the istd peak
                    if component.integral < (max_int * 0.1):
                        continue
                    chrom_data.append(
                        {'file': os.path.basename(chrom.sample_path),
                         'compound': "",
                         'elution_time': round(chrom.time[component.elution_time], 3),
                         'integral': round(component.integral, 2),
                         'rel_integral': round(component.integral/max_int, 2),
                         'concentration': ""
                         }
                    )
                else:
                    self.log_file.info(f"Comonent: {component} is missing 'elution_time' or 'integral'")
            chrom_df = pd.DataFrame(chrom_data)
            if not chrom_df.empty:

                for row, value in enumerate(chrom_df['integral']):
                    chrom_df.loc[row, 'rel_integral'] = chrom_df.loc[row, 'integral']/max_int

            self.log_file.info(f"Chrom DataFrame: {chrom_df}")
            calibration_peaks = pd.concat([calibration_peaks, chrom_df])
        self.log_file.info(f"Full DataFrame: {calibration_peaks}")
        return calibration_peaks


if __name__ == "__main__":
    processor = BatchProcessor()
    # processor.main_calibrate()
    processor.main_process()
