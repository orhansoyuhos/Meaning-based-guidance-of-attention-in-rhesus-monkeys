"""
# Authors: TRHayes, Orhan Soyuhos.
"""
# Standard library
import os
import random
from pathlib import Path
from typing import List, Tuple
import warnings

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
# GLMM data preparation

# Fixation GLMM Method References:
# Hayes, T. R., & Henderson, J. M. (2021). Looking for semantic similarity: What
# a vector-space model of semantics can tell us about attention in real-world
# scenes. Psychological Science, 32(8), 1262-1270.
# Hayes, T. R., & Henderson, J. M. (2022). Scene inversion reveals distinct
# patterns of attention to semantically interpreted and uninterpreted features.
# Cognition, 229, 105231.

# =============================================================================



# Helpers for building the GLMM datasets (fixated and matched non-fixated
# locations). Model fitting is done in R (../../2_GLMM_analyses/GLMM_analysis.Rmd).

def define_mask(diameter):
    """
    Creates a binary circular mask within a square array.
    
    This function generates a 2D numpy array with a circular mask where pixels
    inside the circle are set to 1 and pixels outside are set to 0. 
    
    Parameters
    ----------
    diameter : int
        The width and height of the square array. Must be a positive integer.
        
    Returns
    -------
    numpy.ndarray
        A 2D binary array of shape (diameter, diameter) with a centered
        circular mask. Values are 1 inside the circle and 0 outside.
    """    
    if not isinstance(diameter, int):
        raise ValueError("diameter must be integer")

    center = (int(diameter/2), int(diameter/2))
    radius = min(center[0], center[1], diameter-center[0], diameter-center[1])

    Y, X = np.ogrid[:diameter, :diameter]
    dist_from_center = np.sqrt((X - center[0])**2 + (Y-center[1])**2)

    mask = dist_from_center <= radius
    mask = mask.astype(int)
    return mask
    

def center_proximity_map(image_size, falloff_factor=1.0, clip_values=True):
    """
    Creates a map of normalized inverse Euclidean distance from the center of 
    an image. Used to quantify observer center bias in the fixation GLMM.
    
    Parameters:
    -----------
    image_size : tuple
        Image dimensions as (height, width) in pixels.
    falloff_factor : float, optional
        Exponent applied to the normalized distance before it is inverted
        (default 1.0, a linear falloff). Values above 1 keep proximity high over
        a wider central region and steepen the drop toward the corners.
        
    Returns:
    --------
    numpy.ndarray
        2D array of shape image_size with values representing proximity to center.
    """
    height, width = image_size
    
    # Create coordinate arrays once
    y = np.arange(height)[:, np.newaxis]
    x = np.arange(width)
    
    # Calculate center coordinates
    center_y, center_x = height / 2, width / 2
    
    # Squared Euclidean distance from the image center
    dist_squared = ((y - center_y) ** 2) + ((x - center_x) ** 2)
    
    dist = np.sqrt(dist_squared)
    
    # Normalize by the maximum possible distance (corner to center)
    max_dist = np.sqrt((max(center_y, height - center_y))**2 + 
                        (max(center_x, width - center_x))**2)
    norm_dist = dist / max_dist
    
    # Apply falloff factor if different from default
    if falloff_factor != 1.0:
        norm_dist = norm_dist ** falloff_factor
    
    # Invert the distance
    center_proximity = 1 - norm_dist
        
    return center_proximity


def generate_non_fixated_locations(
    df,
    image_size,
    window_size,
):
    """
    Generate non-fixated locations.

    For each (Subject, Scene), generate random locations that are at least
    `window_size` pixels away from all real fixations. Sampling is done across
    the full image, and the number of generated locations matches the number of
    rows in each subject-scene group.

    Generated non-fixated locations are checked only against real fixations, not
    against each other. If rows with `Fixated == 0` already exist, the function
    returns the input unchanged to avoid duplication.
    """

    # --- do not proceed if non-fixated samples already exist ---
    if 'Fixated' in df.columns and (df['Fixated'] == 0).any():
        warnings.warn(
            "Rows with Fixated == 0 already exist (non-fixated samples appear to have been generated). "
            "Aborting to avoid duplicating non-fixated locations.",
            category=UserWarning
        )
        return df
    # ---------------------------------------------------------------

    width = image_size[1]
    height = image_size[0]

    groups = [group for _, group in df.groupby(['Subject', 'Scene'])]
    non_fixated_list = []

    for group in tqdm(groups, desc="Generating non-fixated locations", unit="group"):
        fixations = group[['x', 'y']].dropna().values

        if fixations.size == 0:
            continue

        subject = group['Subject'].iloc[0]
        scene = group['Scene'].iloc[0]

        # Generate as many points as there are rows in this group.
        # The loop is bounded: if a scene were fixated so densely that no pixel
        # lies >= window_size from every fixation, it would otherwise never end.
        non_fixated_locations = []
        attempts = 0
        max_attempts = 1000 * len(group)
        while len(non_fixated_locations) < len(group):
            if attempts >= max_attempts:
                raise RuntimeError(
                    f"Could not place {len(group)} non-fixated locations for "
                    f"Subject={subject}, Scene={scene} within {max_attempts} attempts "
                    f"(found {len(non_fixated_locations)}). The scene may be too densely "
                    f"fixated for a {window_size}px exclusion radius."
                )
            attempts += 1
            x = np.random.randint(0, width)
            y = np.random.randint(0, height)

            distances = np.sqrt((x - fixations[:, 0])**2 + (y - fixations[:, 1])**2)

            if np.min(distances) >= window_size:
                non_fixated_locations.append((x, y))

        if not non_fixated_locations:
            continue

        non_loc = np.array(non_fixated_locations)

        nf = pd.DataFrame({
            'Subject': subject,
            'Scene': scene,
            'Task': np.nan,
            'Engagement': group['Engagement'].iloc[0] if 'Engagement' in group.columns else np.nan,
            'FixationNumber': group['FixationNumber'].to_numpy() if 'FixationNumber' in group.columns else np.nan,
            'x': non_loc[:, 0],
            'y': non_loc[:, 1],
            'Fixated': 0
        })

        non_fixated_list.append(nf)

    non_fixated_df = (
        pd.concat(non_fixated_list, ignore_index=True)
        if non_fixated_list else pd.DataFrame()
    )

    combined_df = pd.concat([df.reset_index(drop=True), non_fixated_df], ignore_index=True)
    result_df = combined_df.sort_values(by=['Subject', 'Scene']).reset_index(drop=True)

    return result_df
    
# =============================================================================
# Visualization
# =============================================================================


def verify_sampling(df, image_size, window_size, output_dir, seed=1, n_samples=12):
    """
    Performs a sanity check by visualizing fixated and non-fixated points for
    random subject-scene combinations.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        DataFrame containing both fixated and non-fixated points
    image_size : tuple
        Image dimensions as (height, width) in pixels
    window_size : int or float
        Size of fixation window
    output_dir : str
        Directory in which verify_sampling.png and verify_sampling.pdf are saved
    seed : int, optional
        Random seed for reproducibility
    n_samples : int, optional
        Number of subject-scene combinations to sample (default: 12)

    Returns:
    --------
    None (saves the figure to output_dir and prints a summary)
    """
    # Set random seed for reproducibility
    random.seed(seed)
    np.random.seed(seed)
    
    # Get unique subject-scene combinations
    subject_scenes = df[['Subject', 'Scene']].drop_duplicates().values
    
    # If fewer combinations than requested samples, adjust n_samples
    n_samples = min(n_samples, len(subject_scenes))
    
    # Randomly sample subject-scene combinations
    sampled_combinations = random.sample(list(subject_scenes), n_samples)
    
    # Create figure with subplots
    fig = plt.figure(figsize=(17, 12))
    
    # Calculate grid dimensions
    n_rows = int(np.ceil(n_samples / 4))
    n_cols = min(4, n_samples)
    
    # Track violations for summary
    violation_counts = []
    overlap_percentages = []
    
    # Create meshgrid for mask creation (only once)
    x, y = np.meshgrid(np.arange(image_size[1]), np.arange(image_size[0]))
    
    # Process each subject-scene combination
    for i, (subject, scene) in enumerate(sampled_combinations):
        # Create subplot
        ax = fig.add_subplot(n_rows, n_cols, i + 1)
        
        # Get fixations and non-fixations for this subject-scene
        fixations = df[(df['Subject'] == subject) & 
                       (df['Scene'] == scene) & 
                       (df['Fixated'] == 1)][['x', 'y']].values
        
        non_fixations = df[(df['Subject'] == subject) & 
                           (df['Scene'] == scene) & 
                           (df['Fixated'] == 0)][['x', 'y']].values
        
        # Check for violations
        violations = 0
        if len(fixations) > 0 and len(non_fixations) > 0:
            for non_fix in non_fixations:
                distances_squared = (non_fix[0] - fixations[:, 0])**2 + (non_fix[1] - fixations[:, 1])**2
                if np.min(distances_squared) < (window_size ** 2):
                    violations += 1
        
        violation_percentage = (violations / len(non_fixations) * 100) if len(non_fixations) > 0 else 0
        violation_counts.append(violations)
        overlap_percentages.append(violation_percentage)
        
        # Generate mask visualization
        # Fixated masks
        fixated_masks = np.zeros((len(fixations), image_size[0], image_size[1]))
        for j, fixated_location in enumerate(fixations):
            fixated_masks[j, :, :] = np.sqrt((x - fixated_location[0]) ** 2 +
                                            (y - fixated_location[1]) ** 2) < window_size/2
        
        # Non-fixated masks
        non_fixated_masks = np.zeros((len(non_fixations), image_size[0], image_size[1]))
        for j, non_fixated_location in enumerate(non_fixations):
            non_fixated_masks[j, :, :] = np.sqrt((x - non_fixated_location[0]) ** 2 +
                                                (y - non_fixated_location[1]) ** 2) < window_size/2
        
        ax.imshow(np.sum(fixated_masks, axis=0), cmap='hot')
        ax.imshow(np.sum(non_fixated_masks, axis=0), cmap='viridis', alpha=0.5)
        
        # Add title with violation statistics
        ax.set_title(f"Subject: {subject}, Scene: {scene}\n"
                    f"Violations: {violations}/{len(non_fixations)} "
                    f"({violation_percentage:.1f}%)", fontsize=14)
        
        # Add counts to corner
        ax.text(0.02, 0.98, f"Fixated: {len(fixations)}\nNon-fixated: {len(non_fixations)}", 
                transform=ax.transAxes, fontsize=12, 
                verticalalignment='top', color='white',
                bbox=dict(boxstyle='round', facecolor='black', alpha=0.6))
        
        # Turn off axis
        ax.axis('off')
    
    # Add overall summary
    fig.text(0.5, 1.01, 
                f"Overall: {sum(violation_counts)}/{sum(len(df[(df['Subject'] == s) & (df['Scene'] == sc) & (df['Fixated'] == 0)]) for s, sc in sampled_combinations)} "
                f"violations ({sum(violation_counts)/sum(len(df[(df['Subject'] == s) & (df['Scene'] == sc) & (df['Fixated'] == 0)]) for s, sc in sampled_combinations)*100:.1f}%)\n"
                f"Avg violation rate: {np.mean(overlap_percentages):.1f}% ± {np.std(overlap_percentages):.1f}%",
                ha='center', fontsize=16)
    
    # Adjust layout and display
    fig.tight_layout()
    # Save PNG
    png_path = os.path.join(output_dir, "verify_sampling.png")
    fig.savefig(png_path, bbox_inches="tight", pad_inches=0.08, dpi=300)
    # Save PDF
    pdf_path = os.path.join(output_dir, "verify_sampling.pdf")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.08)  

    # Print summary statistics
    print("Summary Statistics:")
    print(f"Total samples checked: {n_samples}")
    print(f"Total violations: {sum(violation_counts)}")
    print(f"Violation percentage: {sum(violation_counts)/sum(len(df[(df['Subject'] == s) & (df['Scene'] == sc) & (df['Fixated'] == 0)]) for s, sc in sampled_combinations)*100:.2f}%")
    print(f"Maximum violation percentage: {max(overlap_percentages):.2f}%")
