"""
Author: Orhan Soyuhos.
"""
# Standard library
import os
import random
from pathlib import Path
from typing import List, Tuple
import itertools

# Core scientific stack
import numpy as np
import pandas as pd
from scipy.ndimage import zoom
from scipy.stats import pearsonr

# Computer vision
import cv2

# Progress bar
from tqdm import tqdm

# Plotting / visualization
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.colors as mc
from matplotlib.ticker import FormatStrFormatter
from pandas.plotting import table
import seaborn as sns
import colorsys

# =============================================================================
# Quality-control plots
# =============================================================================


# Quality-control helpers for the notebooks that build GLMM_data.csv from the
# raw fixations. Model fitting is done in R (../../2_GLMM_analyses/GLMM_analysis.Rmd).

def plot_data_distribution(df, image_width, image_height, fixation_type='real', split_by_condition=False, save_path=None):
    """
    Generates histograms of X, Y, and Duration, optionally splitting by Condition.
    
    Args:
        df (pd.DataFrame): DataFrame with x, y, Duration and Fixated columns (and Condition, if split_by_condition is True).
        image_width (int): The width of the image for the x axis limit.
        image_height (int): The height of the image for the y axis limit.
        fixation_type (str): Type of data to plot. Defaults to 'real'.
        split_by_condition (bool): If True and df has a Condition column, plots its 'Control' and 'Inactivation' levels on separate rows. Not used in this study.
        save_path (str, optional): Directory in which to save the figure; the file name is taken from the plot title (e.g., distribution_of_real_fixations.png).

    Returns:
        tuple: A tuple containing the figure object and summary statistics.
    """
    if fixation_type == 'real':
        plot_df = df[df['Fixated'] == 1].copy()
        title_prefix = 'Distribution of Real Fixations'
    elif fixation_type == 'generated':
        plot_df = df[df['Fixated'] == 0].copy()
        title_prefix = 'Distribution of Generated Locations'
    else:
        plot_df = df.copy()
        title_prefix = 'Distribution of All Data Points'

    if plot_df.empty:
        print(f"No data available for fixation_type='{fixation_type}'.")
        return None, None

    plt.rcParams.update({
        'font.family': 'serif', 'font.size': 12,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.grid': False,
    })

    if split_by_condition and 'Condition' in plot_df.columns:
        nrows = 2
        figsize = (18, 10)
        conditions_to_plot = ['Control', 'Inactivation']
    else:
        nrows = 1
        figsize = (18, 5)
        conditions_to_plot = [None]

    fig, axes = plt.subplots(nrows=nrows, ncols=3, figsize=figsize, dpi=300)

    if nrows == 1:
        axes_grid = [axes]
    else:
        axes_grid = axes

    for row_idx, condition_name in enumerate(conditions_to_plot):
        if condition_name:
            cond_df = plot_df[plot_df['Condition'] == condition_name].copy()
            row_title = f"{condition_name}: "
        else:
            cond_df = plot_df
            row_title = ""

        if cond_df.empty:
            continue

        axes_grid[row_idx][0].hist(cond_df['x'], bins=100, color='skyblue', edgecolor='black')
        axes_grid[row_idx][0].axvline(image_width, linestyle='dashed', color='black')
        axes_grid[row_idx][0].set_xlim(0, image_width)
        axes_grid[row_idx][0].set_title(f'{row_title}Histogram of X Coordinates', fontsize=14)
        axes_grid[row_idx][0].set_xlabel('X Coordinate')
        axes_grid[row_idx][0].set_ylabel('Frequency')

        axes_grid[row_idx][1].hist(cond_df['y'], bins=100, color='lightcoral', edgecolor='black')
        axes_grid[row_idx][1].axvline(image_height, linestyle='dashed', color='black')
        axes_grid[row_idx][1].set_xlim(0, image_height)
        axes_grid[row_idx][1].set_title(f'{row_title}Histogram of Y Coordinates', fontsize=14)
        axes_grid[row_idx][1].set_xlabel('Y Coordinate')

        durations = cond_df['Duration'].dropna()
        if not durations.empty:
            mean_duration = durations.mean()
            axes_grid[row_idx][2].hist(durations, bins=50, color='mediumseagreen', edgecolor='black')
            axes_grid[row_idx][2].axvline(mean_duration, linestyle='dashed', color='black', label=f'Mean: {mean_duration:.2f}')
            axes_grid[row_idx][2].set_title(f'{row_title}Histogram of Durations', fontsize=14)
            axes_grid[row_idx][2].set_xlabel('Duration (ms)')
            axes_grid[row_idx][2].legend()

    fig.suptitle(title_prefix, fontsize=16, y=0.98 if nrows == 2 else 0.9)
    plt.tight_layout(rect=[0, 0.03, 1, 0.95])

    if save_path:
        save_dir = os.path.dirname(save_path)
        if save_dir:
            os.makedirs(save_dir, exist_ok=True)

        safe_filename = title_prefix.replace(' ', '_').lower()
        filename = f"{safe_filename}.png"
        full_path = os.path.join(save_path, filename)
        fig.savefig(full_path)

    stats = {}
    conditions_list = plot_df['Condition'].unique() if split_by_condition and 'Condition' in plot_df.columns else ['All Data']
    
    for cond in conditions_list:
        if cond == 'All Data':
            cond_df = plot_df
        else:
            cond_df = plot_df[plot_df['Condition'] == cond]
    
        durations_cond = cond_df['Duration'].dropna()
        min_x = cond_df['x'].min()
        min_y = cond_df['y'].min()
        max_x = cond_df['x'].max()
        max_y = cond_df['y'].max()
        
        min_duration = durations_cond.min() if not durations_cond.empty else 0
        max_duration = durations_cond.max() if not durations_cond.empty else 0
        mean_duration = durations_cond.mean() if not durations_cond.empty else 0
        
        stats[cond] = (min_x, min_y, max_x, max_y, min_duration, max_duration, mean_duration)
    
    return fig, stats


def display_random_triplet_comparison(image_folder, salience_map_folder, meaning_map_folder,
                                      npz_key='array', cmap_salience='viridis', cmap_meaning='hot'):
    """
    Randomly selects a common base filename from image_folder (for images),
    salience_map_folder (for .npz salience maps), and meaning_map_folder
    (for .npz meaning maps). Loads the corresponding image, salience map,
    and meaning map, then displays them side-by-side.
    
    Parameters:
        image_folder (str): Path to the folder containing image files (e.g., .jpg, .png).
        salience_map_folder (str): Path to the folder containing salience map .npz files.
        meaning_map_folder (str): Path to the folder containing meaning map .npz files.
        npz_key (str, optional): The key to use when loading data from the .npz map files.
                                 Defaults to 'array'.
        cmap_salience (str, optional): Colormap for displaying the salience map.
                                       Defaults to 'viridis'.
        cmap_meaning (str, optional): Colormap for displaying the meaning map.
                                      Defaults to 'hot'.
    """
    # Check if provided folders exist and are not empty
    for folder_path, name in [(image_folder, "Image folder"),
                              (salience_map_folder, "Salience map folder"),
                              (meaning_map_folder, "Meaning map folder")]:
        if not os.path.exists(folder_path):
            print(f"Error: {name} '{folder_path}' does not exist.")
            return
        if not os.listdir(folder_path):
            print(f"Error: {name} '{folder_path}' is empty.")
            return

    # Identify image files and extract their basenames
    image_file_basenames = {}  # Maps basename to its full filename (e.g., "image1" -> "image1.jpg")
    valid_image_extensions = ['.jpg', '.jpeg', '.png', '.bmp', '.gif', '.tiff']
    for filename in os.listdir(image_folder):
        basename, ext = os.path.splitext(filename)
        if ext.lower() in valid_image_extensions:
            image_file_basenames[basename] = filename
    
    if not image_file_basenames:
        print(f"Error: No compatible image files (e.g., .jpg, .png) found in '{image_folder}'.")
        return

    # Identify .npz files in salience map folder and extract their basenames
    salience_map_basenames = {
        os.path.splitext(filename)[0] for filename in os.listdir(salience_map_folder)
        if filename.endswith('.npz')
    }
    if not salience_map_basenames:
        print(f"Error: No .npz files found in salience map folder '{salience_map_folder}'.")
        return

    # Identify .npz files in meaning map folder and extract their basenames
    meaning_map_basenames = {
        os.path.splitext(filename)[0] for filename in os.listdir(meaning_map_folder)
        if filename.endswith('.npz')
    }
    if not meaning_map_basenames:
        print(f"Error: No .npz files found in meaning map folder '{meaning_map_folder}'.")
        return

    # Find basenames that are common across all three folders
    common_basenames = list(
        set(image_file_basenames.keys()) & salience_map_basenames & meaning_map_basenames
    )

    if not common_basenames:
        print("Error: No common base filenames found across the three specified folders. "
              "Please ensure corresponding files share the same base name (e.g., "
              "image_folder/file1.jpg, salience_map_folder/file1.npz, meaning_map_folder/file1.npz).")
        return

    # Randomly select one common basename
    selected_basename = random.choice(common_basenames)
    
    # Determine the full filenames based on the selected basename
    image_actual_filename = image_file_basenames[selected_basename]
    # Assumption: map files are named as 'basename.npz'
    salience_map_actual_filename = selected_basename + '.npz'
    meaning_map_actual_filename = selected_basename + '.npz'

    print(f"\nRandomly selected base name: {selected_basename}")
    print(f"  Image file: {image_actual_filename} (from {image_folder})")
    print(f"  Salience map file: {salience_map_actual_filename} (from {salience_map_folder})")
    print(f"  Meaning map file: {meaning_map_actual_filename} (from {meaning_map_folder})")

    # Construct full paths to the selected files
    path_to_image = os.path.join(image_folder, image_actual_filename)
    path_to_salience_map = os.path.join(salience_map_folder, salience_map_actual_filename)
    path_to_meaning_map = os.path.join(meaning_map_folder, meaning_map_actual_filename)

    try:
        # Load the image and map data
        image_array = mpimg.imread(path_to_image)
        salience_map_array = np.load(path_to_salience_map)[npz_key]
        meaning_map_array = np.load(path_to_meaning_map)[npz_key]

        # Prepare for plotting
        fig, axes = plt.subplots(1, 3, figsize=(19, 6)) # image, salience map, meaning map
        plt.rcParams.update({
            'font.family': 'serif', 'font.size': 10,
            'axes.spines.top': False, 'axes.spines.right': False
        })

        # Plot 1: Image
        axes[0].imshow(image_array)
        axes[0].set_title(f"Image: {image_actual_filename}\nShape: {image_array.shape}", fontsize=10)
        axes[0].axis('off') # Hide axis ticks and labels for images

        # Plot 2: Salience Map
        sal_plot = axes[1].imshow(salience_map_array, cmap=cmap_salience)
        axes[1].set_title(f"Salience Map\nShape: {salience_map_array.shape}", fontsize=10)
        axes[1].set_xlabel("Width")
        axes[1].set_ylabel("Height")
        fig.colorbar(sal_plot, ax=axes[1], fraction=0.046, pad=0.04)

        # Plot 3: Meaning Map
        mean_plot = axes[2].imshow(meaning_map_array, cmap=cmap_meaning)
        axes[2].set_title(f"Meaning Map\nShape: {meaning_map_array.shape}", fontsize=10)
        axes[2].set_xlabel("Width")
        axes[2].set_ylabel("Height")
        fig.colorbar(mean_plot, ax=axes[2], fraction=0.046, pad=0.04)

        fig.suptitle(f"Visual Comparison for '{selected_basename}'", fontsize=14, y=0.90)
        plt.tight_layout(rect=[0, 0.03, 1, 0.95])
        plt.show()

    except FileNotFoundError as e:
        print(f"Error: File not found during loading. Please check paths and filenames. Details: {e}")
    except KeyError:
        print(f"Error: The key '{npz_key}' was not found in one of the .npz files "
              f"('{salience_map_actual_filename}' or '{meaning_map_actual_filename}'). "
              f"Please check the .npz file structure or the 'npz_key' parameter.")
    except Exception as e:
        print(f"An unexpected error occurred while loading or displaying the data: {e}")
