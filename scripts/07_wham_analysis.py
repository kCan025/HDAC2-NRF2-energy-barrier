#!/usr/bin/env python3
"""
WHAM analysis and bootstrap error estimation for PMF.

Reads umbrella sampling distance data, reconstructs PMF via WHAM,
computes bootstrap confidence intervals (200 replicates, 50-ps blocks).

Usage:
  python 07_wham_analysis.py --data umbrella_distances.npz --bins 0.1
  python 08_bootstrap_error.py --data umbrella_distances.npz --n-bootstrap 200
"""

import argparse
import numpy as np
from pathlib import Path


def wham(histograms, centers, k_spring, temp=300.0, tol=1e-3, max_iter=100000):
    """Weighted Histogram Analysis Method for PMF reconstruction.
    
    Parameters
    ----------
    histograms : list of np.ndarray
        Distance histograms for each umbrella window.
    centers : array-like
        Restraint center for each window (Å).
    k_spring : float
        Harmonic force constant (kcal/mol/Å²).
    temp : float
        Temperature (K).
    tol : float
        Convergence tolerance (kcal/mol).
    max_iter : int
        Maximum WHAM iterations.
    
    Returns
    -------
    pmf : np.ndarray
        PMF values at each bin center.
    bin_centers : np.ndarray
        Bin center positions (Å).
    n_iter : int
        Number of WHAM iterations to convergence.
    """
    kT = 0.001987 * temp  # kcal/mol at 300K = 0.5961
    
    # Combine all data to determine bin edges
    all_data = np.concatenate(histograms)
    bin_min, bin_max = all_data.min() - 0.5, all_data.max() + 0.5
    bin_width = 0.1  # Å
    n_bins = int((bin_max - bin_min) / bin_width)
    bin_centers = np.linspace(bin_min + bin_width/2, bin_max - bin_width/2, n_bins)
    
    # Build histogram matrix: H[i,j] = count in window i, bin j
    H = np.zeros((len(histograms), n_bins))
    for i, data in enumerate(histograms):
        hist, _ = np.histogram(data, bins=n_bins, range=(bin_min, bin_max))
        H[i] = hist
    
    # WHAM iteration
    N = H.sum(axis=1)  # total counts per window
    f = np.ones(len(histograms))  # free constants
    
    for iteration in range(max_iter):
        f_old = f.copy()
        
        # Denominator: sum over windows of N[i]*f[i]*exp(-V[i]/kT)
        V = np.zeros_like(H)  # bias potential
        for i, c in enumerate(centers):
            V[i] = 0.5 * k_spring * (bin_centers - c)**2
        
        exp_negV = np.exp(-V / kT)
        denominator = np.sum(N[:, np.newaxis] * f[:, np.newaxis] * exp_negV, axis=0)
        denominator = np.maximum(denominator, 1e-300)
        
        # Unbiased probability
        P = H.sum(axis=0) / denominator
        P = P / P.sum()  # normalize
        
        # Update f
        for i in range(len(histograms)):
            f[i] = 1.0 / np.sum(exp_negV[i] * P * bin_width)
        
        # Check convergence
        delta = np.max(np.abs(np.log(f) - np.log(f_old)))
        if delta < tol:
            break
    
    # PMF from probability
    P = np.maximum(P, 1e-300)
    pmf = -kT * np.log(P)
    pmf -= pmf.min()  # set minimum to zero
    
    return pmf, bin_centers, iteration + 1


def bootstrap_error(histograms, centers, k_spring, n_bootstrap=200, 
                    block_size=50.0, temp=300.0):
    """Bootstrap error estimation with block resampling.
    
    Divides each window's trajectory into blocks of block_size ps,
    resamples blocks with replacement, recomputes PMF for each replicate.
    """
    pmf_samples = []
    
    for b in range(n_bootstrap):
        # Block resampling
        resampled = []
        for data in histograms:
            n_frames = len(data)
            block_n = int(block_size / 0.1)  # frames per block (save every 0.1 ps)
            n_blocks = max(1, n_frames // block_n)
            indices = np.random.choice(n_blocks, size=n_blocks, replace=True)
            new_data = np.concatenate([data[i*block_n:(i+1)*block_n] for i in indices])
            resampled.append(new_data)
        
        pmf, _, _ = wham(resampled, centers, k_spring, temp=temp)
        pmf_samples.append(pmf)
    
    pmf_samples = np.array(pmf_samples)
    pmf_mean = pmf_samples.mean(axis=0)
    pmf_std = pmf_samples.std(axis=0)
    ci_95 = 1.96 * pmf_std
    
    return pmf_mean, pmf_std, ci_95


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', required=True, help='NPZ file with window distances')
    parser.add_argument('--k-spring', type=float, default=10.0, help='Force constant kcal/mol/Å²')
    parser.add_argument('--temp', type=float, default=300.0)
    parser.add_argument('--tol', type=float, default=0.001)
    parser.add_argument('--n-bootstrap', type=int, default=200)
    parser.add_argument('--output', default='pmf_results')
    args = parser.parse_args()
    
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    
    # Load data
    data = np.load(args.data)
    windows = sorted([k for k in data.keys()], key=lambda x: int(x.split('_')[1]))
    histograms = [data[w] for w in windows]
    centers = np.array([int(w.split('_')[1]) for w in windows], dtype=float)
    
    print(f"Loaded {len(windows)} windows: {centers} Å")
    print(f"Total frames per window: {[len(h) for h in histograms]}")
    
    # WHAM
    print("\nRunning WHAM...")
    pmf, bin_centers, n_iter = wham(histograms, centers, args.k_spring, 
                                     args.temp, args.tol)
    print(f"  Converged after {n_iter} iterations")
    print(f"  PMF minimum at {bin_centers[np.argmin(pmf)]:.2f} Å")
    
    # Barrier at 5 Å
    idx_5a = np.argmin(np.abs(bin_centers - 5.0))
    barrier = pmf[idx_5a]
    print(f"  Barrier at 5 Å: {barrier:.2f} kcal/mol ({barrier/(0.001987*args.temp):.1f} kT)")
    
    # Bootstrap
    print(f"\nRunning {args.n_bootstrap} bootstrap replicates...")
    pmf_mean, pmf_std, ci_95 = bootstrap_error(
        histograms, centers, args.k_spring, args.n_bootstrap, temp=args.temp)
    
    print(f"  Barrier at 5 Å: {pmf_mean[idx_5a]:.2f} ± {pmf_std[idx_5a]:.2f} kcal/mol")
    print(f"  95% CI: [{pmf_mean[idx_5a]-ci_95[idx_5a]:.2f}, {pmf_mean[idx_5a]+ci_95[idx_5a]:.2f}]")
    
    # Save results
    np.savetxt(output / 'pmf_profile.tsv',
               np.column_stack([bin_centers, pmf_mean, pmf_std, ci_95]),
               header='distance_A  PMF_kcal/mol  std  CI_95',
               delimiter='\t')
    
    print(f"\n✓ Results saved to {output}/pmf_profile.tsv")


if __name__ == '__main__':
    main()
