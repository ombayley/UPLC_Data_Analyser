#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Author: O. Bayley
Description: *Brief script description*.
"""
import zipfile
import os


def extract_dx(dx_file_path):
    """
    Extracts the contents of a .dx file
    """
    extract_to_path = os.path.abspath(os.path.join(os.path.dirname(dx_file_path), "Extracted_Data"))

    try:

        print(f"Unzipping: {dx_file_path}")
        with zipfile.ZipFile(dx_file_path, 'r') as dx_file_unzipped:
            print(dx_file_unzipped.namelist())
            dx_file_unzipped.extractall(extract_to_path)
            print("Extraction completed successfully.")

    except zipfile.BadZipFile:
        print("Error: The file is not a ZIP file or it is corrupted.")
    except FileNotFoundError:
        print("Error: The ZIP file was not found.")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")


if __name__ =="__main__":
    path = r"C:\Users\obayley\OneDrive - UvA\UPLC data\TFA_eluent_screen_SEC.rslt\MV_coating02.dx"
    extract_dx (path)