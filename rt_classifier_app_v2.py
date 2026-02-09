"""
RT Sequence Classifier - Multi-Use Streamlit App
Supports single sequence analysis and bulk FASTA processing
With Excel/FASTA downloads and comprehensive visualizations

Run with: streamlit run rt_classifier_app_v2.py
"""

import streamlit as st
import re
import io
import tempfile
import zipfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

# Optional imports
try:
    import pandas as pd
    PANDAS_AVAILABLE = True
except ImportError:
    PANDAS_AVAILABLE = False

try:
    import plotly.graph_objects as go
    import plotly.express as px
    PLOTLY_AVAILABLE = True
except ImportError:
    PLOTLY_AVAILABLE = False

# =============================================================================
# CONSERVATION DATA FROM ANALYSIS
# =============================================================================

HYDROPHOBICITY = {
    'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
    'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
    'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
    'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
}

HELIX_PROPENSITY = {
    'A': 1.42, 'R': 0.98, 'N': 0.67, 'D': 1.01, 'C': 0.70,
    'Q': 1.11, 'E': 1.51, 'G': 0.57, 'H': 1.00, 'I': 1.08,
    'L': 1.21, 'K': 1.16, 'M': 1.45, 'F': 1.13, 'P': 0.57,
    'S': 0.77, 'T': 0.83, 'W': 1.08, 'Y': 0.69, 'V': 1.06
}

SHEET_PROPENSITY = {
    'A': 0.83, 'R': 0.93, 'N': 0.89, 'D': 0.54, 'C': 1.19,
    'Q': 1.10, 'E': 0.37, 'G': 0.75, 'H': 0.87, 'I': 1.60,
    'L': 1.30, 'K': 0.74, 'M': 1.05, 'F': 1.38, 'P': 0.55,
    'S': 0.75, 'T': 1.19, 'W': 1.37, 'Y': 1.47, 'V': 1.70
}

# RT Family signatures
RT_FAMILIES = {
    'Group_II_Intron': {
        'length_range': (350, 600),
        'expected_yxdd_pos': (200, 320),
        'required_motifs': ['Y[AS]DD'],
        'optional_motifs': ['LGIP', 'TPQG', 'GFRP'],
        'expected_variant': 'YADD',
        'description': 'Group II Intron RT - Self-splicing introns',
        'color': '#1f77b4'
    },
    'Non_LTR': {
        'length_range': (300, 550),
        'expected_yxdd_pos': (180, 300),
        'required_motifs': ['Y[AIL]DD'],
        'optional_motifs': ['GFRP', '[KR]GIP'],
        'expected_variant': 'YADD',
        'description': 'Non-LTR RT - LINE/SINE elements',
        'color': '#ff7f0e'
    },
    'Retroviral': {
        'length_range': (400, 700),
        'expected_yxdd_pos': (180, 350),
        'required_motifs': ['Y[VM]DD'],
        'optional_motifs': ['LPQG', 'WIN[YF]'],
        'expected_variant': 'YVDD',
        'description': 'Retroviral RT - HIV, MLV, etc.',
        'color': '#2ca02c'
    },
    'Retron': {
        'length_range': (250, 450),
        'expected_yxdd_pos': (130, 250),
        'required_motifs': ['Y[A-Z]DD'],
        'optional_motifs': ['[KR]GIP', 'GFRP'],
        'expected_variant': 'YADD',
        'description': 'Retron RT - Bacterial retroelements',
        'color': '#d62728'
    },
    'Telomerase': {
        'length_range': (500, 900),
        'expected_yxdd_pos': (250, 450),
        'required_motifs': ['[YF][A-Z]DD'],
        'optional_motifs': ['[KR][KR]I[KR]'],
        'expected_variant': 'YVDD/FADD',
        'description': 'Telomerase RT (TERT) - Chromosome maintenance',
        'color': '#9467bd'
    },
    'RNaseH_RT': {
        'length_range': (500, 800),
        'expected_yxdd_pos': (200, 400),
        'required_motifs': ['Y[A-Z]DD'],
        'optional_motifs': ['D[A-Z]{30,100}E[A-Z]{30,100}D'],
        'expected_variant': 'YADD',
        'description': 'RNaseH-containing RT - Has RNA degradation domain',
        'color': '#8c564b'
    },
    'DGR': {
        'length_range': (300, 450),
        'expected_yxdd_pos': (170, 280),
        'required_motifs': ['Y[A-Z]DD'],
        'optional_motifs': ['G[LIV]G', 'AVID'],
        'expected_variant': 'YMDD',
        'description': 'DGR RT - Diversity Generating Retroelements',
        'color': '#e377c2'
    },
    'FXDD_variant': {
        'length_range': (200, 600),
        'expected_yxdd_pos': (100, 300),
        'required_motifs': ['F[A-Z]DD'],
        'optional_motifs': [],
        'expected_variant': 'FADD',
        'description': 'FXDD variant - Uses Phe instead of Tyr',
        'color': '#7f7f7f'
    },
    'PLE': {
        'length_range': (400, 700),
        'expected_yxdd_pos': (200, 400),
        'required_motifs': ['Y[A-Z]DD'],
        'optional_motifs': ['EN'],
        'expected_variant': 'YADD',
        'description': 'Penelope-like elements',
        'color': '#bcbd22'
    },
    'Unk_RT': {
        'length_range': (150, 1000),
        'expected_yxdd_pos': (50, 500),
        'required_motifs': ['[YF][A-Z]DD'],
        'optional_motifs': [],
        'expected_variant': 'YXDD',
        'description': 'Unknown/Unclassified RT family',
        'color': '#17becf'
    },
}

CONSERVATION_CRITERIA = {
    'yxdd_motif': {'weight': 40, 'description': 'YxDD/FxDD catalytic motif'},
    'asp_triad': {'weight': 20, 'description': 'Upstream Asp (catalytic triad)'},
    'glycine_hinges': {'weight': 10, 'description': 'Conserved Gly hinges'},
    'finger_motifs': {'weight': 10, 'description': 'Finger domain motifs (xGIP, xFRP)'},
    'palm_motifs': {'weight': 5, 'description': 'Palm domain motifs (xPQG)'},
    'length_appropriate': {'weight': 5, 'description': 'Appropriate length for RT'},
    'aa_composition': {'weight': 5, 'description': 'Amino acid composition'},
    'structure_prediction': {'weight': 5, 'description': 'Secondary structure balance'},
}

# =============================================================================
# ANALYSIS FUNCTIONS
# =============================================================================

def clean_sequence(seq):
    """Clean and validate protein sequence."""
    seq = seq.upper().strip()
    seq = re.sub(r'[^A-Z]', '', seq)
    seq = re.sub(r'[BJOUXZ]', '', seq)
    return seq


def find_yxdd_motif(seq):
    """Find YxDD or FxDD catalytic motif."""
    results = []
    
    for match in re.finditer(r'Y([A-Z])DD', seq):
        results.append({
            'type': 'YxDD',
            'variant': match.group(0),
            'position': match.start() + 1,
            'x_residue': match.group(1)
        })
    
    for match in re.finditer(r'F([A-Z])DD', seq):
        results.append({
            'type': 'FxDD',
            'variant': match.group(0),
            'position': match.start() + 1,
            'x_residue': match.group(1)
        })
    
    return results


def find_upstream_asp(seq, yxdd_pos):
    """Find upstream catalytic Asp."""
    candidates = []
    for i in range(max(0, yxdd_pos - 180), max(0, yxdd_pos - 40)):
        if seq[i] == 'D':
            candidates.append({
                'position': i + 1,
                'distance_to_yxdd': yxdd_pos - i
            })
    return candidates


def find_conserved_motifs(seq):
    """Find all conserved RT motifs."""
    motifs = {}
    
    patterns = {
        'LGIP': r'LGIP',
        'xGIP': r'[A-Z]GIP',
        'GFRP': r'GFRP',
        'xFRP': r'[A-Z]FRP',
        'TPQG': r'TPQG',
        'LPQG': r'LPQG',
        'xPQG': r'[A-Z]PQG',
        'WINY': r'WIN[YF]',
        'GxG': r'G[A-Z]G',
        'KxK': r'K[A-Z]K',
        'AVID': r'AVID',
        'GIG': r'G[LIV]G',
        'RNaseH_DEDD': r'D[A-Z]{20,80}E[A-Z]{20,80}D[A-Z]{10,40}D',
    }
    
    for name, pattern in patterns.items():
        matches = list(re.finditer(pattern, seq))
        if matches:
            motifs[name] = [{'match': m.group(0), 'position': m.start() + 1} for m in matches]
    
    return motifs


def count_conserved_glycines(seq, yxdd_pos):
    """Count glycines in conserved positions relative to YxDD."""
    conserved_g = []
    for i, aa in enumerate(seq):
        if aa == 'G':
            rel_pos = (i + 1) - yxdd_pos
            if rel_pos in range(-50, -30) or rel_pos in range(40, 70):
                conserved_g.append({'position': i + 1, 'relative': rel_pos})
    return conserved_g


def calculate_aa_composition(seq):
    """Calculate amino acid composition."""
    counts = Counter(seq)
    total = len(seq) if len(seq) > 0 else 1
    
    return {
        'hydrophobic': sum(counts[aa] for aa in 'AILMFVW') / total * 100,
        'charged': sum(counts[aa] for aa in 'DEKRH') / total * 100,
        'polar': sum(counts[aa] for aa in 'STNQ') / total * 100,
        'glycine': counts['G'] / total * 100,
        'proline': counts['P'] / total * 100,
        'aromatic': sum(counts[aa] for aa in 'FYW') / total * 100,
    }


def predict_secondary_structure(seq):
    """Predict secondary structure propensities."""
    if len(seq) == 0:
        return {'helix_propensity': 0, 'sheet_propensity': 0, 'helix_rich': False, 'sheet_rich': False}
    helix_score = sum(HELIX_PROPENSITY.get(aa, 1.0) for aa in seq) / len(seq)
    sheet_score = sum(SHEET_PROPENSITY.get(aa, 1.0) for aa in seq) / len(seq)
    
    return {
        'helix_propensity': helix_score,
        'sheet_propensity': sheet_score,
        'helix_rich': helix_score > 1.05,
        'sheet_rich': sheet_score > 1.10,
    }


def calculate_hydrophobicity_profile(seq, window=9):
    """Calculate hydrophobicity profile."""
    profile = []
    half = window // 2
    for i in range(len(seq)):
        start = max(0, i - half)
        end = min(len(seq), i + half + 1)
        window_seq = seq[start:end]
        score = sum(HYDROPHOBICITY.get(aa, 0) for aa in window_seq) / len(window_seq)
        profile.append(score)
    return profile


def classify_rt_family(seq, yxdd_info, motifs):
    """Classify sequence into RT family."""
    seq_len = len(seq)
    scores = {}
    
    for family, criteria in RT_FAMILIES.items():
        if family == 'Unk_RT':
            continue
            
        score = 0
        reasons = []
        
        # Length check
        min_len, max_len = criteria['length_range']
        if min_len <= seq_len <= max_len:
            score += 20
            reasons.append(f"Length {seq_len} in range ({min_len}-{max_len})")
        
        # YxDD position check
        if yxdd_info:
            yxdd_pos = yxdd_info[0]['position']
            min_pos, max_pos = criteria['expected_yxdd_pos']
            if min_pos <= yxdd_pos <= max_pos:
                score += 20
                reasons.append(f"YxDD at position {yxdd_pos} (expected {min_pos}-{max_pos})")
            
            # Variant check
            variant = yxdd_info[0]['variant']
            if criteria['expected_variant'] in variant or variant in criteria['expected_variant']:
                score += 15
                reasons.append(f"Variant {variant} matches expected")
        
        # Required motifs
        for pattern in criteria['required_motifs']:
            if re.search(pattern, seq):
                score += 20
                reasons.append(f"Has required motif: {pattern}")
        
        # Optional motifs
        for pattern in criteria['optional_motifs']:
            if re.search(pattern, seq):
                score += 10
                reasons.append(f"Has optional motif: {pattern}")
        
        scores[family] = {'score': score, 'reasons': reasons}
    
    # Find best match
    best_family = max(scores.keys(), key=lambda x: scores[x]['score'])
    best_score = scores[best_family]['score']
    
    # If score too low, classify as unknown
    if best_score < 35:
        best_family = 'Unk_RT'
    
    return best_family, scores


def calculate_rt_score(seq):
    """Calculate overall RT probability score."""
    results = {
        'is_rt': False,
        'confidence': 0,
        'score_breakdown': {},
        'family': None,
        'warnings': [],
        'details': {}
    }
    
    seq = clean_sequence(seq)
    if len(seq) < 100:
        results['warnings'].append("Sequence too short for RT analysis")
        return results
    
    total_score = 0
    max_score = sum(c['weight'] for c in CONSERVATION_CRITERIA.values())
    
    # 1. YxDD motif (40 points)
    yxdd = find_yxdd_motif(seq)
    if yxdd:
        total_score += 40
        results['score_breakdown']['yxdd_motif'] = {'score': 40, 'max': 40, 'found': yxdd}
        results['details']['yxdd'] = yxdd
    else:
        results['score_breakdown']['yxdd_motif'] = {'score': 0, 'max': 40, 'found': None}
        results['warnings'].append("No YxDD/FxDD catalytic motif found")
    
    # 2. Upstream Asp (20 points)
    if yxdd:
        upstream_d = find_upstream_asp(seq, yxdd[0]['position'])
        if upstream_d:
            total_score += 20
            results['score_breakdown']['asp_triad'] = {'score': 20, 'max': 20, 'found': upstream_d[:3]}
        else:
            results['score_breakdown']['asp_triad'] = {'score': 0, 'max': 20, 'found': None}
    else:
        results['score_breakdown']['asp_triad'] = {'score': 0, 'max': 20, 'found': None}
    
    # 3. Conserved motifs
    motifs = find_conserved_motifs(seq)
    results['details']['motifs'] = motifs
    
    # Finger motifs (10 points)
    finger_score = 0
    if 'xGIP' in motifs or 'LGIP' in motifs:
        finger_score += 5
    if 'xFRP' in motifs or 'GFRP' in motifs:
        finger_score += 5
    total_score += finger_score
    results['score_breakdown']['finger_motifs'] = {'score': finger_score, 'max': 10, 'found': motifs}
    
    # Palm motifs (5 points)
    palm_score = 0
    if 'xPQG' in motifs or 'TPQG' in motifs or 'LPQG' in motifs:
        palm_score += 5
    total_score += palm_score
    results['score_breakdown']['palm_motifs'] = {'score': palm_score, 'max': 5, 'found': motifs}
    
    # 4. Glycine hinges (10 points)
    if yxdd:
        conserved_g = count_conserved_glycines(seq, yxdd[0]['position'])
        g_score = min(10, len(conserved_g) * 2)
        total_score += g_score
        results['score_breakdown']['glycine_hinges'] = {'score': g_score, 'max': 10, 'found': conserved_g}
    else:
        results['score_breakdown']['glycine_hinges'] = {'score': 0, 'max': 10, 'found': []}
    
    # 5. Length (5 points)
    if 200 <= len(seq) <= 900:
        total_score += 5
        results['score_breakdown']['length_appropriate'] = {'score': 5, 'max': 5, 'value': len(seq)}
    else:
        results['score_breakdown']['length_appropriate'] = {'score': 0, 'max': 5, 'value': len(seq)}
        results['warnings'].append(f"Unusual length for RT: {len(seq)}")
    
    # 6. AA composition (5 points)
    composition = calculate_aa_composition(seq)
    results['details']['composition'] = composition
    comp_score = 0
    if 30 <= composition['hydrophobic'] <= 45:
        comp_score += 2
    if 20 <= composition['charged'] <= 35:
        comp_score += 2
    if 4 <= composition['glycine'] <= 10:
        comp_score += 1
    total_score += comp_score
    results['score_breakdown']['aa_composition'] = {'score': comp_score, 'max': 5, 'value': composition}
    
    # 7. Secondary structure (5 points)
    ss = predict_secondary_structure(seq)
    results['details']['secondary_structure'] = ss
    ss_score = 0
    if 0.95 <= ss['helix_propensity'] <= 1.15:
        ss_score += 2.5
    if 0.95 <= ss['sheet_propensity'] <= 1.20:
        ss_score += 2.5
    total_score += ss_score
    results['score_breakdown']['structure_prediction'] = {'score': ss_score, 'max': 5, 'value': ss}
    
    # Calculate confidence
    results['confidence'] = (total_score / max_score) * 100
    results['is_rt'] = results['confidence'] >= 50
    
    # Classify family
    if yxdd:
        family, family_scores = classify_rt_family(seq, yxdd, motifs)
        results['family'] = family
        results['family_scores'] = family_scores
    
    return results


def calculate_rt_score_simple(seq):
    """Simplified RT score calculation for bulk processing."""
    results = {
        'is_rt': False,
        'confidence': 0,
        'family': None,
        'yxdd_variant': None,
        'yxdd_position': None,
        'has_upstream_asp': False,
        'motifs_found': [],
        'seq_length': len(seq),
        # Sequence properties
        'hydrophobic_pct': 0,
        'charged_pct': 0,
        'polar_pct': 0,
        'glycine_pct': 0,
        'proline_pct': 0,
        'aromatic_pct': 0,
        'helix_propensity': 0,
        'sheet_propensity': 0,
    }
    
    seq = clean_sequence(seq)
    if len(seq) < 100:
        return results
    
    results['seq_length'] = len(seq)
    total_score = 0
    max_score = 100
    
    # 1. YxDD motif (40 points)
    yxdd = find_yxdd_motif(seq)
    if yxdd:
        total_score += 40
        results['yxdd_variant'] = yxdd[0]['variant']
        results['yxdd_position'] = yxdd[0]['position']
    
    # 2. Upstream Asp (20 points)
    if yxdd:
        upstream_d = find_upstream_asp(seq, yxdd[0]['position'])
        if upstream_d:
            total_score += 20
            results['has_upstream_asp'] = True
    
    # 3. Conserved motifs
    motifs = find_conserved_motifs(seq)
    results['motifs_found'] = list(motifs.keys())
    
    if 'xGIP' in motifs or 'LGIP' in motifs:
        total_score += 5
    if 'xFRP' in motifs or 'GFRP' in motifs:
        total_score += 5
    if 'xPQG' in motifs or 'TPQG' in motifs or 'LPQG' in motifs:
        total_score += 5
    
    # 4. Glycine hinges
    if yxdd:
        conserved_g = count_conserved_glycines(seq, yxdd[0]['position'])
        total_score += min(10, len(conserved_g) * 2)
    
    # 5. Length
    if 200 <= len(seq) <= 900:
        total_score += 5
    
    # 6. AA composition - calculate and store
    composition = calculate_aa_composition(seq)
    results['hydrophobic_pct'] = round(composition['hydrophobic'], 2)
    results['charged_pct'] = round(composition['charged'], 2)
    results['polar_pct'] = round(composition['polar'], 2)
    results['glycine_pct'] = round(composition['glycine'], 2)
    results['proline_pct'] = round(composition['proline'], 2)
    results['aromatic_pct'] = round(composition['aromatic'], 2)
    
    if 30 <= composition['hydrophobic'] <= 45:
        total_score += 2
    if 20 <= composition['charged'] <= 35:
        total_score += 2
    if 4 <= composition['glycine'] <= 10:
        total_score += 1
    
    # 7. Secondary structure - calculate and store
    ss = predict_secondary_structure(seq)
    results['helix_propensity'] = round(ss['helix_propensity'], 3)
    results['sheet_propensity'] = round(ss['sheet_propensity'], 3)
    
    # Calculate confidence
    results['confidence'] = (total_score / max_score) * 100
    results['is_rt'] = results['confidence'] >= 50
    
    # Classify family
    if yxdd:
        family, _ = classify_rt_family(seq, yxdd, motifs)
        results['family'] = family
    
    return results


def parse_fasta_string(fasta_content):
    """Parse FASTA content from string."""
    sequences = []
    header = None
    sequence = []
    
    for line in fasta_content.strip().split('\n'):
        line = line.strip()
        if line.startswith('>'):
            if header is not None:
                sequences.append((header, ''.join(sequence)))
            header = line[1:]
            sequence = []
        elif line:
            sequence.append(line)
    
    if header is not None:
        sequences.append((header, ''.join(sequence)))
    
    return sequences


def process_single_sequence(header, seq):
    """Process a single sequence and return results dict."""
    seq_id = header.split()[0]
    
    # Extract FL and CR values from header
    fl_match = re.search(r'FL=(\d+)', header)
    cr_match = re.search(r'CR=(\d+)', header)
    fl_value = fl_match.group(1) if fl_match else ''
    cr_value = cr_match.group(1) if cr_match else ''
    
    result = calculate_rt_score_simple(seq)
    
    return {
        'seq_id': seq_id,
        'header': header,
        'sequence': seq,
        'FL': fl_value,
        'CR': cr_value,
        'is_rt': result['is_rt'],
        'confidence': round(result['confidence'], 2),
        'family': result['family'] if result['family'] else 'Non-RT',
        'yxdd_variant': result['yxdd_variant'] if result['yxdd_variant'] else '',
        'yxdd_position': result['yxdd_position'] if result['yxdd_position'] else '',
        'has_upstream_asp': result['has_upstream_asp'],
        'motifs_found': ','.join(result['motifs_found']),
        'seq_length': result['seq_length'],
        # Sequence properties
        'hydrophobic_pct': result['hydrophobic_pct'],
        'charged_pct': result['charged_pct'],
        'polar_pct': result['polar_pct'],
        'glycine_pct': result['glycine_pct'],
        'proline_pct': result['proline_pct'],
        'aromatic_pct': result['aromatic_pct'],
        'helix_propensity': result['helix_propensity'],
        'sheet_propensity': result['sheet_propensity'],
    }


def generate_fasta_content(results_list, include_sequence=True):
    """Generate FASTA format string from results."""
    lines = []
    for r in results_list:
        header = f">{r['header']} family={r['family']} conf={r['confidence']}"
        lines.append(header)
        if include_sequence:
            seq = r['sequence']
            for i in range(0, len(seq), 60):
                lines.append(seq[i:i+60])
    return '\n'.join(lines)


def create_complete_zip_download(results, rt_hits, non_dgr_rt, family_counts, variant_counts):
    """Create complete ZIP file with all results - Excel, TSV, and all FASTA files."""
    zip_buffer = io.BytesIO()
    
    with zipfile.ZipFile(zip_buffer, 'w', zipfile.ZIP_DEFLATED) as zf:
        
        # 1. Excel report
        if PANDAS_AVAILABLE:
            excel_buffer = io.BytesIO()
            
            # Define column order with sequence properties
            all_columns = ['seq_id', 'FL', 'CR', 'is_rt', 'confidence', 'family', 
                           'yxdd_variant', 'yxdd_position', 'has_upstream_asp', 
                           'motifs_found', 'seq_length', 
                           'hydrophobic_pct', 'charged_pct', 'polar_pct', 
                           'glycine_pct', 'proline_pct', 'aromatic_pct',
                           'helix_propensity', 'sheet_propensity']
            
            rt_columns = ['seq_id', 'FL', 'CR', 'confidence', 'family', 
                          'yxdd_variant', 'yxdd_position', 'has_upstream_asp', 
                          'motifs_found', 'seq_length',
                          'hydrophobic_pct', 'charged_pct', 'polar_pct', 
                          'glycine_pct', 'proline_pct', 'aromatic_pct',
                          'helix_propensity', 'sheet_propensity']
            
            with pd.ExcelWriter(excel_buffer, engine='openpyxl') as writer:
                # Summary sheet
                summary_data = {
                    'Metric': ['Total Sequences', 'RT Hits', 'Non-RT', 'DGR Count', 'Non-DGR RT'],
                    'Count': [
                        len(results), 
                        len(rt_hits), 
                        len(results) - len(rt_hits),
                        family_counts.get('DGR', 0), 
                        len(non_dgr_rt)
                    ]
                }
                pd.DataFrame(summary_data).to_excel(writer, sheet_name='Summary', index=False)
                
                # Family distribution
                if family_counts:
                    family_data = {
                        'Family': list(family_counts.keys()),
                        'Count': list(family_counts.values()),
                        'Percentage': [round(100*v/len(rt_hits), 2) if rt_hits else 0 for v in family_counts.values()]
                    }
                    pd.DataFrame(family_data).sort_values('Count', ascending=False).to_excel(
                        writer, sheet_name='Family_Distribution', index=False)
                
                # YxDD variant distribution
                if variant_counts:
                    variant_data = {
                        'Variant': list(variant_counts.keys()),
                        'Count': list(variant_counts.values()),
                        'Percentage': [round(100*v/len(rt_hits), 2) if rt_hits else 0 for v in variant_counts.values()]
                    }
                    pd.DataFrame(variant_data).sort_values('Count', ascending=False).to_excel(
                        writer, sheet_name='YxDD_Variants', index=False)
                
                # All RT hits
                if rt_hits:
                    df_rt = pd.DataFrame(rt_hits)
                    df_rt = df_rt[rt_columns]
                    df_rt.to_excel(writer, sheet_name='All_RT_Hits', index=False)
                
                # Non-DGR RT
                if non_dgr_rt:
                    df_no_dgr = pd.DataFrame(non_dgr_rt)
                    df_no_dgr = df_no_dgr[rt_columns]
                    df_no_dgr.to_excel(writer, sheet_name='RT_No_DGR', index=False)
                
                # All results (sample if too large)
                df_all = pd.DataFrame(results)
                df_all = df_all[all_columns]
                if len(df_all) > 100000:
                    df_all = df_all.head(100000)
                df_all.to_excel(writer, sheet_name='All_Results', index=False)
            
            excel_buffer.seek(0)
            zf.writestr('RT_analysis_results.xlsx', excel_buffer.getvalue())
        
        # 2. TSV file (complete)
        if PANDAS_AVAILABLE:
            df = pd.DataFrame(results)
            tsv_columns = ['seq_id', 'FL', 'CR', 'is_rt', 'confidence', 'family', 
                    'yxdd_variant', 'yxdd_position', 'has_upstream_asp', 
                    'motifs_found', 'seq_length',
                    'hydrophobic_pct', 'charged_pct', 'polar_pct',
                    'glycine_pct', 'proline_pct', 'aromatic_pct',
                    'helix_propensity', 'sheet_propensity']
            df = df[tsv_columns]
            zf.writestr('RT_analysis_all_results.tsv', df.to_csv(sep='\t', index=False))
        
        # 3. Summary text file
        summary_txt = []
        summary_txt.append("=" * 60)
        summary_txt.append("RT SEQUENCE CLASSIFIER - ANALYSIS REPORT")
        summary_txt.append("=" * 60)
        summary_txt.append("")
        summary_txt.append(f"Total sequences analyzed: {len(results):,}")
        summary_txt.append(f"RT hits (confidence >= threshold): {len(rt_hits):,}")
        summary_txt.append(f"Non-RT sequences: {len(results) - len(rt_hits):,}")
        summary_txt.append(f"DGR sequences: {family_counts.get('DGR', 0):,}")
        summary_txt.append(f"Non-DGR RT sequences: {len(non_dgr_rt):,}")
        summary_txt.append("")
        summary_txt.append("-" * 40)
        summary_txt.append("FAMILY DISTRIBUTION")
        summary_txt.append("-" * 40)
        for family, count in sorted(family_counts.items(), key=lambda x: -x[1]):
            pct = 100 * count / len(rt_hits) if rt_hits else 0
            summary_txt.append(f"{family}: {count:,} ({pct:.1f}%)")
        summary_txt.append("")
        summary_txt.append("-" * 40)
        summary_txt.append("YxDD VARIANT DISTRIBUTION (Top 10)")
        summary_txt.append("-" * 40)
        for variant, count in sorted(variant_counts.items(), key=lambda x: -x[1])[:10]:
            pct = 100 * count / len(rt_hits) if rt_hits else 0
            summary_txt.append(f"{variant}: {count:,} ({pct:.1f}%)")
        
        zf.writestr('summary.txt', '\n'.join(summary_txt))
        
        # 4. FASTA files
        # All RT hits
        if rt_hits:
            zf.writestr('fasta/All_RT_hits.fasta', generate_fasta_content(rt_hits))
        
        # Non-DGR RT
        if non_dgr_rt:
            zf.writestr('fasta/RT_no_DGR.fasta', generate_fasta_content(non_dgr_rt))
        
        # Individual families
        families_to_export = ['DGR', 'Retroviral', 'Retron', 'Group_II_Intron', 'Non_LTR', 
                              'Telomerase', 'RNaseH_RT', 'FXDD_variant', 'PLE', 'Unk_RT']
        for family in families_to_export:
            family_seqs = [r for r in rt_hits if r['family'] == family]
            if family_seqs:
                zf.writestr(f'fasta/{family}.fasta', generate_fasta_content(family_seqs))
        
        # Other families (not in the list)
        other_seqs = [r for r in rt_hits if r['family'] not in families_to_export and r['family'] != 'Non-RT']
        if other_seqs:
            zf.writestr('fasta/Other_families.fasta', generate_fasta_content(other_seqs))
    
    zip_buffer.seek(0)
    return zip_buffer


# =============================================================================
# STREAMLIT APP
# =============================================================================

def display_single_sequence_results(seq, results):
    """Display detailed results for single sequence analysis."""
    st.header("Results")
    
    # Main verdict
    col1, col2, col3 = st.columns(3)
    
    with col1:
        if results['is_rt']:
            st.success(f"✅ **This IS a Reverse Transcriptase**")
        else:
            st.error(f"❌ **This is NOT a Reverse Transcriptase**")
    
    with col2:
        confidence = results['confidence']
        st.metric("Confidence Score", f"{confidence:.1f}%")
    
    with col3:
        if results['family']:
            st.metric("Predicted Family", results['family'])
        else:
            st.metric("Predicted Family", "Unknown")
    
    # Score breakdown
    st.subheader("Score Breakdown")
    
    if PLOTLY_AVAILABLE:
        breakdown_data = []
        for criterion, data in results['score_breakdown'].items():
            breakdown_data.append({
                'Criterion': CONSERVATION_CRITERIA[criterion]['description'],
                'Score': data['score'],
                'Max': data['max'],
                'Percentage': (data['score'] / data['max'] * 100) if data['max'] > 0 else 0
            })
        
        fig = go.Figure()
        fig.add_trace(go.Bar(
            x=[d['Criterion'] for d in breakdown_data],
            y=[d['Score'] for d in breakdown_data],
            name='Score',
            marker_color='rgb(55, 83, 109)'
        ))
        fig.add_trace(go.Bar(
            x=[d['Criterion'] for d in breakdown_data],
            y=[d['Max'] - d['Score'] for d in breakdown_data],
            name='Remaining',
            marker_color='rgb(200, 200, 200)'
        ))
        fig.update_layout(
            barmode='stack',
            title='Conservation Score Breakdown',
            xaxis_tickangle=-45,
            height=400
        )
        st.plotly_chart(fig, use_container_width=True)
    
    # Detailed findings
    col1, col2 = st.columns(2)
    
    with col1:
        st.subheader("🎯 Catalytic Motif")
        if results['details'].get('yxdd'):
            for yxdd in results['details']['yxdd']:
                st.success(f"**{yxdd['variant']}** found at position **{yxdd['position']}**")
        else:
            st.error("No YxDD/FxDD motif found")
        
        st.subheader("🔧 Other Motifs Found")
        motifs = results['details'].get('motifs', {})
        if motifs:
            for name, matches in motifs.items():
                st.write(f"**{name}**: {', '.join([m['match'] for m in matches])}")
        else:
            st.write("No additional conserved motifs found")
    
    with col2:
        st.subheader("📊 Sequence Properties")
        st.write(f"**Length:** {len(seq)} aa")
        
        comp = results['details'].get('composition', {})
        if comp:
            st.write(f"**Hydrophobic:** {comp['hydrophobic']:.1f}% (RT typical: 36%)")
            st.write(f"**Charged:** {comp['charged']:.1f}% (RT typical: 29%)")
            st.write(f"**Glycine:** {comp['glycine']:.1f}% (RT typical: 6%)")
        
        ss = results['details'].get('secondary_structure', {})
        if ss:
            st.write(f"**Helix propensity:** {ss['helix_propensity']:.2f}")
            st.write(f"**Sheet propensity:** {ss['sheet_propensity']:.2f}")
    
    # Warnings
    if results['warnings']:
        st.subheader("⚠️ Warnings")
        for warning in results['warnings']:
            st.warning(warning)
    
    # Family classification details
    if results.get('family_scores'):
        st.subheader("🏷️ Family Classification")
        
        family_data = []
        for family, data in results['family_scores'].items():
            family_data.append({
                'Family': family,
                'Score': data['score'],
                'Reasons': '; '.join(data['reasons'][:3])
            })
        
        family_data = sorted(family_data, key=lambda x: -x['Score'])
        
        for fd in family_data[:4]:
            with st.expander(f"{fd['Family']} (Score: {fd['Score']})"):
                st.write(RT_FAMILIES[fd['Family']]['description'])
                st.write(f"**Evidence:** {fd['Reasons']}")
    
    # Hydrophobicity profile
    if PLOTLY_AVAILABLE:
        st.subheader("📈 Hydrophobicity Profile")
        profile = calculate_hydrophobicity_profile(seq)
        
        fig2 = go.Figure()
        fig2.add_trace(go.Scatter(
            x=list(range(1, len(profile) + 1)),
            y=profile,
            mode='lines',
            name='Hydrophobicity',
            line=dict(color='blue')
        ))
        
        if results['details'].get('yxdd'):
            for yxdd in results['details']['yxdd']:
                fig2.add_vline(x=yxdd['position'], line_dash="dash", line_color="red",
                              annotation_text=yxdd['variant'])
        
        fig2.update_layout(
            title='Hydrophobicity Profile (window=9)',
            xaxis_title='Position',
            yaxis_title='Hydrophobicity Score',
            height=300
        )
        fig2.add_hline(y=0, line_dash="dot", line_color="gray")
        st.plotly_chart(fig2, use_container_width=True)


def display_bulk_results(results, rt_hits, non_dgr_rt, family_counts, variant_counts):
    """Display summary results and charts for bulk analysis."""
    st.header("📊 Analysis Results")
    
    # Key metrics
    col1, col2, col3, col4 = st.columns(4)
    
    with col1:
        st.metric("Total Sequences", f"{len(results):,}")
    with col2:
        st.metric("RT Hits", f"{len(rt_hits):,}")
    with col3:
        dgr_count = family_counts.get('DGR', 0)
        st.metric("DGR Sequences", f"{dgr_count:,}")
    with col4:
        st.metric("Non-DGR RT", f"{len(non_dgr_rt):,}")
    
    st.markdown("---")
    
    # Charts
    if PLOTLY_AVAILABLE and rt_hits:
        col1, col2 = st.columns(2)
        
        with col1:
            st.subheader("Family Distribution")
            
            # Pie chart
            fig_pie = px.pie(
                values=list(family_counts.values()),
                names=list(family_counts.keys()),
                title="RT Family Distribution",
                color_discrete_sequence=px.colors.qualitative.Set3
            )
            fig_pie.update_traces(textposition='inside', textinfo='percent+label')
            st.plotly_chart(fig_pie, use_container_width=True)
        
        with col2:
            st.subheader("YxDD Variant Distribution")
            
            # Bar chart for variants
            top_variants = dict(sorted(variant_counts.items(), key=lambda x: -x[1])[:10])
            fig_bar = px.bar(
                x=list(top_variants.keys()),
                y=list(top_variants.values()),
                title="Top 10 YxDD Variants",
                labels={'x': 'Variant', 'y': 'Count'},
                color=list(top_variants.values()),
                color_continuous_scale='Viridis'
            )
            fig_bar.update_layout(showlegend=False)
            st.plotly_chart(fig_bar, use_container_width=True)
        
        # Length distribution
        st.subheader("Sequence Length Distribution")
        lengths = [r['seq_length'] for r in rt_hits]
        
        fig_hist = px.histogram(
            x=lengths,
            nbins=50,
            title="Length Distribution of RT Sequences",
            labels={'x': 'Sequence Length (aa)', 'y': 'Count'},
            color_discrete_sequence=['#1f77b4']
        )
        st.plotly_chart(fig_hist, use_container_width=True)
        
        # Confidence distribution
        st.subheader("Confidence Score Distribution")
        confidences = [r['confidence'] for r in rt_hits]
        
        fig_conf = px.histogram(
            x=confidences,
            nbins=20,
            title="Confidence Score Distribution",
            labels={'x': 'Confidence (%)', 'y': 'Count'},
            color_discrete_sequence=['#2ca02c']
        )
        st.plotly_chart(fig_conf, use_container_width=True)
    
    # Data tables
    st.subheader("📋 Summary Tables")
    
    tab1, tab2 = st.tabs(["Family Distribution", "YxDD Variants"])
    
    with tab1:
        if family_counts:
            family_df = pd.DataFrame({
                'Family': list(family_counts.keys()),
                'Count': list(family_counts.values()),
                'Percentage': [f"{100*v/len(rt_hits):.2f}%" for v in family_counts.values()]
            }).sort_values('Count', ascending=False)
            st.dataframe(family_df, use_container_width=True)
    
    with tab2:
        if variant_counts:
            variant_df = pd.DataFrame({
                'Variant': list(variant_counts.keys()),
                'Count': list(variant_counts.values()),
                'Percentage': [f"{100*v/len(rt_hits):.2f}%" for v in variant_counts.values()]
            }).sort_values('Count', ascending=False).head(20)
            st.dataframe(variant_df, use_container_width=True)


def main():
    st.set_page_config(
        page_title="RT Sequence Classifier",
        page_icon="🧬",
        layout="wide"
    )
    
    st.title("🧬 Reverse Transcriptase (RT) Sequence Classifier")
    st.markdown("""
    **Analyze protein sequences to determine if they are Reverse Transcriptases**
    
    Supports both **single sequence** analysis and **bulk FASTA** file processing.
    """)
    
    # Sidebar
    st.sidebar.header("About")
    st.sidebar.markdown("""
    This tool checks for:
    - **YxDD/FxDD** catalytic motif
    - **Upstream Asp** (catalytic triad)
    - **Conserved Gly** hinges
    - **Finger domain** motifs
    - **Palm domain** motifs
    - **Amino acid** composition
    - **Secondary structure** balance
    """)
    
    st.sidebar.header("RT Families")
    st.sidebar.markdown("""
    - **Group II Intron** - YADD
    - **Non-LTR** - YADD
    - **Retroviral** - YVDD
    - **Retron** - YADD
    - **Telomerase** - FADD/YVDD
    - **DGR** - YMDD
    - **FXDD variant** - FADD
    """)
    
    # Mode selection
    mode = st.radio(
        "Select Analysis Mode:",
        ["Single Sequence", "Bulk FASTA Upload"],
        horizontal=True
    )
    
    st.markdown("---")
    
    if mode == "Single Sequence":
        # =====================================================================
        # SINGLE SEQUENCE MODE
        # =====================================================================
        st.header("📝 Single Sequence Analysis")
        
        sequence_input = st.text_area(
            "Paste protein sequence (FASTA or plain):",
            height=200,
            placeholder="Enter protein sequence here or paste FASTA format..."
        )
        
        if st.button("🔍 Analyze Sequence", type="primary"):
            if not sequence_input:
                st.error("Please enter a sequence")
            else:
                # Clean input
                lines = sequence_input.strip().split('\n')
                if lines[0].startswith('>'):
                    seq = ''.join(lines[1:])
                else:
                    seq = ''.join(lines)
                
                seq = clean_sequence(seq)
                
                if len(seq) < 50:
                    st.error("Sequence too short (minimum 50 aa)")
                else:
                    with st.spinner("Analyzing sequence..."):
                        results = calculate_rt_score(seq)
                    
                    display_single_sequence_results(seq, results)
    
    else:
        # =====================================================================
        # BULK FASTA MODE
        # =====================================================================
        st.header("📁 Bulk FASTA Analysis")
        
        # Initialize session state variables
        if 'analysis_complete' not in st.session_state:
            st.session_state.analysis_complete = False
        if 'results' not in st.session_state:
            st.session_state.results = None
        if 'rt_hits' not in st.session_state:
            st.session_state.rt_hits = None
        if 'non_dgr_rt' not in st.session_state:
            st.session_state.non_dgr_rt = None
        if 'family_counts' not in st.session_state:
            st.session_state.family_counts = None
        if 'variant_counts' not in st.session_state:
            st.session_state.variant_counts = None
        
        uploaded_file = st.file_uploader(
            "Upload FASTA file",
            type=['fasta', 'fa', 'faa', 'txt'],
            help="Upload a FASTA file containing multiple protein sequences",
            key="fasta_uploader"
        )
        
        # Advanced options
        with st.expander("⚙️ Advanced Options"):
            col1, col2 = st.columns(2)
            with col1:
                confidence_threshold = st.slider(
                    "RT Confidence Threshold (%)",
                    min_value=30,
                    max_value=80,
                    value=50,
                    help="Minimum confidence score to classify as RT"
                )
            with col2:
                exclude_dgr = st.checkbox("Exclude DGR from main results", value=False)
        
        # Reset analysis if new file uploaded
        if uploaded_file is not None:
            # Check if this is a new file
            file_id = f"{uploaded_file.name}_{uploaded_file.size}"
            if 'current_file_id' not in st.session_state or st.session_state.current_file_id != file_id:
                st.session_state.current_file_id = file_id
                st.session_state.analysis_complete = False
                st.session_state.results = None
            
            # Read file
            content = uploaded_file.read().decode('utf-8')
            uploaded_file.seek(0)  # Reset file pointer for potential re-read
            sequences = parse_fasta_string(content)
            
            st.info(f"📊 Loaded **{len(sequences):,}** sequences from file")
            
            # Store sequences in session state
            st.session_state.sequences = sequences
            
            if st.button("🚀 Run Analysis", type="primary"):
                # Process sequences
                results = []
                progress_bar = st.progress(0)
                status_text = st.empty()
                
                total = len(sequences)
                for i, (header, seq) in enumerate(sequences):
                    result = process_single_sequence(header, seq)
                    # Apply custom threshold
                    result['is_rt'] = result['confidence'] >= confidence_threshold
                    if not result['is_rt']:
                        result['family'] = 'Non-RT'
                    results.append(result)
                    
                    if (i + 1) % 1000 == 0 or (i + 1) == total:
                        progress_bar.progress((i + 1) / total)
                        status_text.text(f"Processed {i+1:,} / {total:,} sequences...")
                
                status_text.text("✅ Analysis complete!")
                progress_bar.empty()
                
                # Calculate statistics
                rt_hits = [r for r in results if r['is_rt']]
                non_dgr_rt = [r for r in rt_hits if r['family'] != 'DGR']
                family_counts = Counter(r['family'] for r in rt_hits if r['family'] and r['family'] != 'Non-RT')
                variant_counts = Counter(r['yxdd_variant'] for r in rt_hits if r['yxdd_variant'])
                
                # Store results in session state
                st.session_state.results = results
                st.session_state.rt_hits = rt_hits
                st.session_state.non_dgr_rt = non_dgr_rt
                st.session_state.family_counts = family_counts
                st.session_state.variant_counts = variant_counts
                st.session_state.analysis_complete = True
        
        # Display results if analysis is complete
        if st.session_state.analysis_complete and st.session_state.results is not None:
            results = st.session_state.results
            rt_hits = st.session_state.rt_hits
            non_dgr_rt = st.session_state.non_dgr_rt
            family_counts = st.session_state.family_counts
            variant_counts = st.session_state.variant_counts
            
            # Clear results button
            if st.button("🔄 Clear Results & Start New Analysis", type="secondary"):
                st.session_state.analysis_complete = False
                st.session_state.results = None
                st.session_state.rt_hits = None
                st.session_state.non_dgr_rt = None
                st.session_state.family_counts = None
                st.session_state.variant_counts = None
                st.session_state.current_file_id = None
                st.rerun()
            
            # Display results
            display_bulk_results(results, rt_hits, non_dgr_rt, family_counts, variant_counts)
            
            # Download section
            st.markdown("---")
            st.header("📥 Download Results")
            
            st.markdown("""
            **Download includes:**
            - 📊 Excel report (multi-sheet with all statistics)
            - 📄 TSV file (complete results table)
            - 📝 Summary text file
            - 📁 FASTA files by family (in `/fasta` folder)
            """)
            
            # Single comprehensive ZIP download
            zip_data = create_complete_zip_download(results, rt_hits, non_dgr_rt, family_counts, variant_counts)
            st.download_button(
                label="📦 Download All Results (ZIP)",
                data=zip_data,
                file_name="RT_analysis_complete.zip",
                mime="application/zip",
                key="download_complete_zip",
                type="primary"
            )
    
    # Footer
    st.markdown("---")
    st.markdown("""
    **RT Sequence Classifier** | Based on conservation analysis of RT sequences  
    **Conserved features:** YxDD motif (99%), Asp triad (95%), Gly hinges (87-95%)
    """)


if __name__ == "__main__":
    main()
