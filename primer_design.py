"""
========================================================================================
                      HIGH-THROUGHPUT PRIMER DESIGN & ANALYSIS ENGINE
========================================================================================
This script performs an exhaustive evaluation of manual primers and executes a sliding-
window discovery algorithm to find the top 10 optimal primer pairs for a given gene. 
It utilizes comprehensive thermodynamic and structural profiling via Primer3 to ensure 
high PCR efficiency and specificity.

KEY FEATURES & METHODOLOGY:
1. Manual Primer Evaluation:
   - Evaluates pre-designed primers for melting temperature (Tm), GC content, and 
     secondary structures (hairpins and homodimers).
   - Maps exact genomic coordinates, strand orientation, and expected product sizes.

2. Advanced 3'-End Integrity & Stability:
   - Calculates the exact thermodynamic stability (dG) of the final 5 bases at the 
     3'-end to prevent non-specific priming or low extension efficiency.
   - Filters out toxic 3'-end motifs (consecutive G/C runs or unfavorable terminal 'T').

3. High-Fidelity Sequence Profiling:
   - Assesses sequence linguistic complexity to eliminate low-complexity runs.
   - Scans for dinucleotide repeats (e.g., ATATAT) and internal palindromic sites 
     to minimize secondary structures.
   - Screen pairs for dangerous 3'-end complementarity to actively avoid primer-dimers.

4. PCR Optimization & Multi-Task Export:
   - Generates precise, recommended annealing temperatures (Ta) and full PCR cycling 
     protocols based on empirical formulas.
   - Cross-references primer coordinates against custom exon boundaries to identify 
     splice-junction-spanning candidates (crucial for RT-qPCR).
   - Employs a robust multi-threaded 'ThreadPoolExecutor' to score and rank millions 
     of potential combinations in parallel via a strict structural penalty system.

OUTPUTS GENERATED:
   - Interactive HTML Master Report with visual gene mapping and alignment highlights.
   - Plain-text Top 10 Ranked Report ordered by strict biological penalty scores.
   - Standardized FASTA and CSV exports for immediate procurement or downstream R/Excel analysis.
========================================================================================
"""

import sys
import datetime
import time
import re
import csv
from pathlib import Path
from itertools import combinations
import primer3

import os
from concurrent.futures import ProcessPoolExecutor, as_completed

import itertools
import warnings
warnings.filterwarnings("ignore", category=UserWarning)
# ==========================================
#             CONFIGURATION
# ==========================================
cpu_cores = os.cpu_count() or 4 
CONFIG = {
    # --- GENE FILE INPUT ---
    "gene_file": r"F:\Thesis duc\immunity primer\RPS18_40S_ribosomal_protein_S18\RPS18-40S-ribosomal-protein-S18-primer-pairs.fasta",
    # --- PRIMER INPUT (Manual Primers) ---
    "primers": {
        "Fwd_Swim":      "AGCAATACAGATCCATGGGA",
        "Rev_Swim":      "TGAAGCACCTCATTCATCATCC",
    },

    # --- OUTPUT DIRECTORY ---
    "output_dir": r"F:\Thesis duc\immunity primer\RPS18_40S_ribosomal_protein_S18",
    
    "filename": "Merged_Master_Report.html",
    "top10_filename": "Top10_Best_Primers_Report.txt",
    "fasta_filename": "Manual_Primers_Export.fasta",
    "csv_filename": "Master_Primers_Data.csv",

    # --- BIOLOGICAL ANNOTATIONS ---
    "exon_boundaries": [], # e.g., [245, 489, 732] - موقعیت پایان هر اگزون برای بررسی Junction

    # --- THERMODYNAMICS ---
    "thermo": {
        'mv_conc': 50.0,       # Na+ (mM)
        'dv_conc': 1.5,        # Mg2+ (mM)
        'dntp_conc': 0.2,      # dNTPs (mM)
        'dna_conc': 250.0,     # Primer Conc (nM)
        'temp_c': 37.0         # Reference Temp
    },
    
    "warn_strict": -3.0, 
    "warn_weak": -1.0,

    # ==========================================
    #   SCORING WEIGHTS & DISCOVERY RULES
    # ==========================================
    "discovery": {
        "min_len": 20,
        "max_len": 22,
        "min_product_size": 80,
        "max_product_size": 160, 
        "max_poly_x": 4,           # حداکثر تکرار مجاز یک نوکلئوتید (مثلا AAAA)
        "max_dinuc_repeat": 3,     # حداکثر تکرار مجاز دونوکلئوتیدی
        "min_complexity": 0.6,     # حداقل پیچیدگی زبانی مجاز
        "min_gc": 40.0,            # حداقل GC% کاندیدای پرایمر
        "max_gc": 60.0,            # حداکثر GC% کاندیدای پرایمر
        "min_tm": 55.0,            # حداقل Tm کاندیدای پرایمر (°C)
        "max_tm": 65.0             # حداکثر Tm کاندیدای پرایمر (°C)
    },
    "scoring_weights": {
        "ideal_tm": 60.0,  "weight_tm_dev": 1.5,      
        "ideal_gc": 50.0,  "weight_gc_dev": 0.5,      
        "weight_delta_tm": 2.0,    
        "weight_hairpin": 3.0,     
        "weight_homodimer": 3.0,   
        "weight_heterodimer": 4.0, 
        
        # --- SCIENTIFIC 3'-END PENALTIES ---
        "weight_no_gc_clamp": 5.0,       # نداشتن GC در انتهای 3
        "weight_heavy_gc_clamp": 12.0,   # داشتن بیش از 3 عدد GC متوالی در انتهای 3 (بسیار خطرناک)
        "weight_poly_x": 4.0,
        "weight_3prime_poly_x": 10.0,    # تکرار در انتهای 3
        "weight_3prime_t": 5.0,
        "weight_dinuc_repeat": 4.0,
        "weight_low_complexity": 8.0,
        "weight_palindrome": 6.0,
        "weight_3prime_dimer_dg": 10.0,  # جریمه بر اساس انرژی آزاد دیمر انتهای 3
        "weight_3prime_contiguous": 15.0 # جریمه اتصال متوالی در انتهای 3
    }
}

# ==========================================
#           HELPER FUNCTIONS
# ==========================================
def read_gene_sequence(filepath):
    if not filepath: return None
    path = Path(filepath)
    if not path.exists():
        print(f"⚠️ Warning: Gene file not found at {filepath}")
        return None
    with open(path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    return "".join([line.strip() for line in lines if not line.startswith(">")]).upper()

def get_rev_complement(seq):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N':'N'}
    return "".join(reversed([complement.get(base, base) for base in list(seq)]))

def calc_product_size_logic(p1_data, p2_data):
    sense = None
    antisense = None
    if p1_data['strand'] == 'sense': sense = p1_data
    if p1_data['strand'] == 'antisense': antisense = p1_data
    if p2_data['strand'] == 'sense': sense = p2_data
    if p2_data['strand'] == 'antisense': antisense = p2_data

    if sense and antisense:
        if antisense['end'] > sense['start']:
            size = antisense['end'] - sense['start']
            return f"{size} bp", size
    return "N/A (Check Strands)", 0

def check_gc_clamp(seq):
    if len(seq) < 2: return False
    return seq[-1] in ['G', 'C'] or seq[-2] in ['G', 'C']

def get_max_poly_x(seq):
    max_run = 1
    for base in ['A', 'C', 'G', 'T']:
        matches = re.findall(f'{base}+', seq)
        if matches:
            run = max([len(m) for m in matches])
            if run > max_run:
                max_run = run
    return max_run



# --- NEW HELPER FUNCTIONS FOR BIOLOGICAL CHECKS ---

def calc_3prime_stability(seq, thermo):
    """ 
    محاسبه پایداری ترمودینامیکی 5 نوکلئوتید انتهایی با مکمل دقیق خودش (Terminal Pentamer Stability)
    این انرژی باید بین -5 تا -9 باشد. کمتر یا بیشتر بودن ریسک دارد.
    """
    if len(seq) < 5: return 0.0
    pentamer = seq[-5:]
    rc_pentamer = get_rev_complement(pentamer)
    thermo_kwargs = {k:v for k,v in thermo.items() if k != 'temp_c'}
    # محاسبه Heterodimer پنْتامر با مکمل دقیق خودش
    dg = primer3.calc_heterodimer(pentamer, rc_pentamer, **thermo_kwargs).dg / 1000
    return dg

def analyze_3prime_end(seq):
    """ 
    بررسی دقیق ساختار 3': تشخیص T انتهایی، طول دقیق GC Clamp و تکرارهای متوالی
    """
    if len(seq) < 5: return {"gc_clamp_len": 0, "has_3prime_t": False, "poly_x_3prime": 0}
    
    has_3prime_t = (seq[-1] == 'T')
    
    # شمارش دقیق GC فقط در نقطه اتصال 3' (عقب‌گرد)
    gc_clamp_len = 0
    for base in reversed(seq):
        if base in ['G', 'C']: gc_clamp_len += 1
        else: break
        
    # بررسی Runs (Poly-X) به طور خاص در 5 باز انتهایی
    poly_x_3prime = get_max_poly_x(seq[-5:])
    
    return {
        "gc_clamp_len": gc_clamp_len,
        "has_3prime_t": has_3prime_t,
        "poly_x_3prime": poly_x_3prime
    }

def get_max_dinucleotide_repeat(seq):
    """ تشخیص تکرارهای دی‌نوکلئوتیدی با Regex دقیق """
    # الگو: هر دو نوکلئوتیدی که پشت سر هم عیناً تکرار شود
    matches = re.finditer(r'([ACGT]{2})\1+', seq)
    max_repeat = 0
    for m in matches:
        repeat_count = len(m.group(0)) // 2
        if repeat_count > max_repeat:
            max_repeat = repeat_count
    return max_repeat

def check_3prime_cross_dimer(seq1, seq2, thermo, check_len=7):
    """
    محاسبه Contiguous Complementarity و ΔG دقیقاً برای ناحیه 3' دو پرایمر
    """
    if len(seq1) < check_len or len(seq2) < check_len: return 0, 0.0
    
    end1 = seq1[-check_len:]
    rc_end2 = get_rev_complement(seq2[-check_len:])
    
    # 1. پیدا کردن طولانی‌ترین اتصال متوالی از دقیقاً انتهای 3' به سمت داخل
    max_contiguous = 0
    current = 0
    for a, b in zip(reversed(end1), reversed(rc_end2)):
        if a == b: 
            current += 1
            max_contiguous = max(max_contiguous, current)
        else: 
            break # اتصال متوالی از بین رفت
            
    # 2. محاسبه انرژی آزاد فقط برای انتهای 3' با انتهای 3' پرایمر مقابل
    thermo_kwargs = {k:v for k,v in thermo.items() if k != 'temp_c'}
    end_dg = primer3.calc_heterodimer(end1, seq2[-check_len:], **thermo_kwargs).dg / 1000
    
    return max_contiguous, end_dg


def recommend_annealing_temp(tm_fwd, tm_rev):
    """ محاسبه Ta بر اساس فرمول استاندارد """
    tm_min = min(tm_fwd, tm_rev)
    ta_conservative = tm_min - 5
    return {
        "ta_conservative": round(ta_conservative, 1),
        "cycling_suggestion": f"95°C 3min | 35x[95°C 30s → {round(ta_conservative, 1)}°C 30s → 72°C 30s] | 72°C 5min"
    }

def spans_exon_junction(primer_start, primer_end, exon_boundaries):
    """ بررسی اینکه آیا پرایمر از مرز دو اگزون عبور می‌کند یا خیر """
    for boundary in exon_boundaries:
        if primer_start < boundary < primer_end:
            return True
    return False

def calc_sequence_complexity(seq):
    """ محاسبه Linguistic Complexity توالی """
    total_unique = set()
    total_possible = 0
    for k in range(1, min(5, len(seq))):
        kmers = set(seq[i:i+k] for i in range(len(seq)-k+1))
        total_unique.update(kmers)
        total_possible += min(4**k, len(seq)-k+1)
    return len(total_unique) / total_possible if total_possible > 0 else 0

def has_internal_palindrome(seq, min_len=6):
    """ بررسی وجود توالی‌های پالیندروم داخلی """
    for i in range(len(seq) - min_len + 1):
        for j in range(i + min_len, len(seq) + 1):
            subseq = seq[i:j]
            if subseq == get_rev_complement(subseq):
                return True, subseq
    return False, None

# ==========================================
#           CALCULATION ENGINE
# ==========================================
class PrimerCalculator:
    def __init__(self, config):
        self.thermo = config["thermo"]
        self.gene_seq = read_gene_sequence(config.get("gene_file"))
        self.config = config

    def find_in_gene(self, primer_seq):
        if not self.gene_seq: 
            return {"desc": "No Gene Loaded", "start": -1, "end": -1, "strand": None}
        primer_seq = primer_seq.upper()
        fwd_loc = self.gene_seq.find(primer_seq)
        if fwd_loc != -1:
            return {"desc": f"Sense: {fwd_loc+1}-{fwd_loc+len(primer_seq)}", "start": fwd_loc, "end": fwd_loc + len(primer_seq), "strand": "sense"}
        rc_seq = get_rev_complement(primer_seq)
        rev_loc = self.gene_seq.find(rc_seq)
        if rev_loc != -1:
            return {"desc": f"Anti-Sense: {rev_loc+1}-{rev_loc+len(primer_seq)}", "start": rev_loc, "end": rev_loc + len(primer_seq), "strand": "antisense"}
        return {"desc": "❌ Not Found", "start": -1, "end": -1, "strand": None}

    def analyze_primer_full(self, name, seq):
        seq = seq.strip().upper()
        loc_data = self.find_in_gene(seq)
        thermo_kwargs = {k:v for k,v in self.thermo.items() if k!='temp_c'}
        gc = (seq.count('G') + seq.count('C')) / len(seq) * 100
        tm = primer3.calc_tm(seq, **thermo_kwargs)
        hp = primer3.calc_hairpin(seq, output_structure=True, **self.thermo)
        hm = primer3.calc_homodimer(seq, output_structure=True, **self.thermo)
        
        # Core Checks
        has_gc_clamp = check_gc_clamp(seq)
        max_poly = get_max_poly_x(seq)
        
        # New Biological Checks
        stability_3prime = calc_3prime_stability(seq, self.thermo)
        end_analysis = analyze_3prime_end(seq)
        dinuc_repeat = get_max_dinucleotide_repeat(seq)
        complexity = calc_sequence_complexity(seq)
        has_palin, palin_seq = has_internal_palindrome(seq)
        crosses_exon = spans_exon_junction(loc_data["start"], loc_data["end"], self.config.get("exon_boundaries", []))

        hp_color = "#28a745"
        if hp.dg/1000 < self.config["warn_weak"]: hp_color = "#fd7e14"
        if hp.dg/1000 < self.config["warn_strict"]: hp_color = "#dc3545"

        hm_color = "#28a745"
        if hm.dg/1000 < self.config["warn_weak"]: hm_color = "#fd7e14"
        if hm.dg/1000 < self.config["warn_strict"]: hm_color = "#dc3545"

        return {
            "name": name, "seq": seq, "len": len(seq),
            "loc_desc": loc_data["desc"], "start": loc_data["start"], "end": loc_data["end"], "strand": loc_data["strand"],
            "gc": gc, "tm": tm,
            "hp_dg": hp.dg/1000, "hp_tm": hp.tm, "hp_struct": hp.ascii_structure, "hp_color": hp_color,
            "hm_dg": hm.dg/1000, "hm_tm": hm.tm, "hm_struct": hm.ascii_structure, "hm_color": hm_color,
            "gc_clamp": has_gc_clamp, "poly_x": max_poly,
            "stability_3prime": stability_3prime, 
            "end_analysis": end_analysis, 
            "bases_3prime": {"ends_with_T": end_analysis["has_3prime_t"]}, # پل ارتباطی برای جلوگیری از خطای HTML
            "dinuc_repeat": dinuc_repeat, "complexity": complexity,
            "has_palin": has_palin, "palin_seq": palin_seq, "crosses_exon": crosses_exon
        }

    def analyze_pair(self, p1_data, p2_data):
        res = primer3.calc_heterodimer(p1_data['seq'], p2_data['seq'], output_structure=True, **self.thermo)
        prod_size_str, prod_size_int = calc_product_size_logic(p1_data, p2_data)
        
        # New Pair Checks
        comp_3prime_len, comp_3prime_dg = check_3prime_cross_dimer(p1_data['seq'], p2_data['seq'], self.thermo)
        ta_info = recommend_annealing_temp(p1_data['tm'], p2_data['tm'])

        color = "#28a745"
        if res.dg/1000 < self.config["warn_weak"]: color = "#fd7e14"
        if res.dg/1000 < self.config["warn_strict"]: color = "#dc3545"
        
        return {
            "p1": p1_data['name'], "p2": p2_data['name'],
            "dg": res.dg/1000, "tm": res.tm, "struct": res.ascii_structure, "color": color,
            "product_size": prod_size_str, "product_size_int": prod_size_int,
            "comp_3prime_len": comp_3prime_len, 
            "comp_3prime_dg": comp_3prime_dg,
            "comp_3prime": comp_3prime_len,  # پل ارتباطی برای جلوگیری از خطای HTML
            "ta_info": ta_info,
            "p1_data": p1_data, "p2_data": p2_data
        }

# ==========================================
#   PRIMER DISCOVERY & SCORING ALGORITHM
# ==========================================
class PrimerDiscoverer:
    def __init__(self, calc_engine, config):
        self.calc = calc_engine
        self.gene = calc_engine.gene_seq
        self.config = config
        self.weights = config["scoring_weights"]
        self.rules = config["discovery"]

    def score_primer(self, primer_data):
        # 🔴 خط قرمز ساختارهای ثانویه: رد صلاحیت قطعی پرایمرهای خطرناک
        if primer_data['hp_dg'] < -3.0: return 9999.0  # هیرپین قوی‌تر از -3 ممنوع
        if primer_data['hm_dg'] < -4.0: return 9999.0  # سلف‌دیمر قوی‌تر از -4 ممنوع
        
        penalty = 0.0
        penalty += abs(primer_data['tm'] - self.weights['ideal_tm']) * self.weights['weight_tm_dev']
        penalty += abs(primer_data['gc'] - self.weights['ideal_gc']) * self.weights['weight_gc_dev']
        
        if primer_data['hp_dg'] < 0:
            penalty += abs(primer_data['hp_dg']) * self.weights['weight_hairpin']
        if primer_data['hm_dg'] < 0:
            penalty += abs(primer_data['hm_dg']) * self.weights['weight_homodimer']
            
        clamp_len = primer_data['end_analysis']['gc_clamp_len']
        if clamp_len == 0:
            penalty += self.weights['weight_no_gc_clamp']
        elif clamp_len >= 3:
            penalty += (clamp_len - 2) * self.weights['weight_heavy_gc_clamp']
            
        if primer_data['poly_x'] > self.rules['max_poly_x']:
            penalty += (primer_data['poly_x'] - self.rules['max_poly_x']) * self.weights['weight_poly_x']
            
        if primer_data['end_analysis']['poly_x_3prime'] >= 3:
            penalty += self.weights['weight_3prime_poly_x']
            
        if primer_data['end_analysis']['has_3prime_t']:
            penalty += self.weights['weight_3prime_t']
            
        if primer_data['stability_3prime'] < -9.0 or primer_data['stability_3prime'] > -5.0:
             penalty += abs(primer_data['stability_3prime'] + 7.0) * 2
             
        if primer_data['dinuc_repeat'] > self.rules['max_dinuc_repeat']:
            penalty += (primer_data['dinuc_repeat'] - self.rules['max_dinuc_repeat']) * self.weights['weight_dinuc_repeat']
            
        if primer_data['complexity'] < self.rules['min_complexity']:
            penalty += self.weights['weight_low_complexity']
            
        if primer_data['has_palin']:
            penalty += self.weights['weight_palindrome']
            
        return penalty

    def score_pair(self, pair_data):
        # 🔴 خط قرمز کراس‌دیمر: رد صلاحیت قطعی جفت‌های دارای دیمر قوی
        if pair_data['dg'] < -4.5: return 9999.0  # کراس‌دیمر قوی‌تر از -4.5 کاملاً ممنوع
        if pair_data['comp_3prime_dg'] < -3.5: return 9999.0 # دیمر در ناحیه 3' به شدت خطرناک است
        
        p1 = pair_data['p1_data']
        p2 = pair_data['p2_data']
        
        score_p1 = self.score_primer(p1)
        score_p2 = self.score_primer(p2)
        
        # اگر یکی از پرایمرها رد صلاحیت شده باشد، کل جفت رد می‌شود
        if score_p1 >= 9999.0 or score_p2 >= 9999.0: return 9999.0
        
        total_penalty = score_p1 + score_p2
        total_penalty += abs(p1['tm'] - p2['tm']) * self.weights['weight_delta_tm']
        
        if pair_data['dg'] < 0:
            total_penalty += abs(pair_data['dg']) * self.weights['weight_heterodimer']
            
        if pair_data['comp_3prime_len'] >= 2:
            penalty_multiplier = 2 ** pair_data['comp_3prime_len']
            total_penalty += penalty_multiplier * self.weights['weight_3prime_contiguous']
            
        if pair_data['comp_3prime_dg'] < -3.0:
            total_penalty += abs(pair_data['comp_3prime_dg']) * self.weights['weight_3prime_dimer_dg']
            
        return total_penalty
    

    # 🔴 تابع جایگزین برای process_pair
    def process_pair(self, args):
        fwd, rev = args
        # بررسی طول محصول حذف شد، چون فقط جفت‌های معتبر به اینجا می‌رسند
        pair_data = self.calc.analyze_pair(fwd, rev)
        pair_data['score'] = self.score_pair(pair_data)
        return pair_data

    # 🔴 تابع اصلی اسکن و کشف پرایمرها
    def discover_top_primers(self):
        if not self.gene:
            print("⚠️ Cannot run discovery: No gene sequence found.")
            return []

        print("🔍 Scanning sequence for all possible primers (Sliding Window)...")
        fwd_candidates = []
        rev_candidates = []

        gene_len = len(self.gene)
        min_L = self.rules['min_len']
        max_L = self.rules['max_len']
        
        # حلقه‌های اسکن توالی و یافتن کاندیداها (که پاک شده بود)
        for length in range(min_L, max_L + 1):
            for i in range(gene_len - length + 1):
                seq = self.gene[i:i+length]
                
                gc = (seq.count('G') + seq.count('C')) / length * 100
                if gc < self.rules['min_gc'] or gc > self.rules['max_gc']: continue
                
                thermo_kwargs = {k:v for k,v in self.calc.thermo.items() if k!='temp_c'}
                tm = primer3.calc_tm(seq, **thermo_kwargs)
                if tm < self.rules['min_tm'] or tm > self.rules['max_tm']: continue

                fwd_data = self.calc.analyze_primer_full(f"Fwd_{i}", seq)
                rev_seq = get_rev_complement(seq)
                rev_data = self.calc.analyze_primer_full(f"Rev_{i}", rev_seq)

                fwd_candidates.append(fwd_data)
                rev_candidates.append(rev_data)

        print(f"🧬 Found {len(fwd_candidates)} Sense and {len(rev_candidates)} Anti-Sense valid candidates.")

        # 🔴 استراتژی طلایی: پیش‌فیلتر کردن جفت‌ها بر اساس فاصله مکانی
        print("✂️ Pre-filtering pairs by product size to eliminate useless IPC overhead...")
        min_prod = self.rules['min_product_size']
        max_prod = self.rules['max_product_size']
        
        valid_pairs_to_process = []
        for f in fwd_candidates:
            for r in rev_candidates:
                # فقط جفت‌هایی که در بازه سایز محصول (۱۵۰ تا ۲۰۰) هستند را نگه می‌داریم
                if r['end'] > f['start']:
                    prod_size = r['end'] - f['start']
                    if min_prod <= prod_size <= max_prod:
                        valid_pairs_to_process.append((f, r))

        total_pairs = len(valid_pairs_to_process)
        if total_pairs == 0:
            print("⚠️ No valid primer pairs found within the specified product size range.")
            return []

        # تنظیم هوشمند سایز قطعات بر اساس تعداد جفت‌های واقعی
        chunk_size = max(1000, total_pairs // 20) 
        total_chunks = (total_pairs + chunk_size - 1) // chunk_size

        print(f"⚖️ Forming pairs and calculating scores ({total_pairs:,} HIGH-POTENTIAL combinations)...")
        print("⏳ Processing in low-RAM mode with ETA tracking. Please wait...\n")

        # به جای تولید تمام ترکیبات، فقط جفت‌های فیلتر شده را به ژنراتور می‌دهیم
        pair_gen = iter(valid_pairs_to_process)
        top10_valid_pairs = []
        disqualified_count = 0
        
        # متغیرهای زمان‌سنجی
        chunks_processed = 0
        start_time = time.time()

        # تشخیص هوشمند تعداد هسته‌های CPU سیستم شما
        cpu_cores = os.cpu_count() or 4 
        print(f"🔥 Engaging Multi-Processing Engine using {cpu_cores} CPU Cores...")

        # استفاده از ProcessPoolExecutor برای درگیر کردن ۱۰۰٪ پردازنده
        with ProcessPoolExecutor(max_workers=cpu_cores) as executor:
            while True:
                chunk = list(itertools.islice(pair_gen, chunk_size))
                if not chunk:
                    break
                
                # پردازش موازی فقط روی کاندیداهای طلایی
                for result in executor.map(self.process_pair, chunk):
                    if result and result['score'] < 9999.0:
                        top10_valid_pairs.append(result)
                    else:
                        disqualified_count += 1
                
                # مدیریت رم و فیلتر کردن ۱۰ تای برتر
                top10_valid_pairs.sort(key=lambda x: x['score'])
                top10_valid_pairs = top10_valid_pairs[:10]

                # منطق به‌روزرسانی تایمر در ترمینال
                chunks_processed += 1
                elapsed_time = time.time() - start_time
                time_per_chunk = elapsed_time / chunks_processed
                remaining_seconds = (total_chunks - chunks_processed) * time_per_chunk
                
                rem_mins, rem_secs = divmod(int(remaining_seconds), 60)
                elap_mins, elap_secs = divmod(int(elapsed_time), 60)
                percent = (chunks_processed / total_chunks) * 100
                
                sys.stdout.write(f"\r🚀 Progress: {percent:.1f}% | Elapsed: {elap_mins:02d}:{elap_secs:02d} | ETA: {rem_mins:02d}:{rem_secs:02d} remaining...")
                sys.stdout.flush()

        print("\n\n✅ Processing complete!")
        print(f"🚫 Disqualified pairs (score 9999) excluded from ranking: {disqualified_count:,} of {total_pairs:,}")
        if not top10_valid_pairs:
            print("⚠️ All pairs were disqualified by the structural rules. No valid pairs to report.")
        return top10_valid_pairs

# ==========================================
#           EXPORTERS
# ==========================================
def export_primers_fasta(singles, filepath):
    """خروجی مستقیم برای ارسال به Primer-BLAST یا IDT"""
    with open(filepath, 'w', encoding="utf-8") as f:
        for p in singles:
            f.write(f">{p['name']} | Tm={p['tm']:.1f} | GC={p['gc']:.1f}%\n")
            f.write(f"{p['seq']}\n")

def export_to_csv(singles, filepath):
    """برای تجزیه‌وتحلیل بیشتر در Excel/R"""
    with open(filepath, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=[
            'name','seq','len','tm','gc','hp_dg','hm_dg',
            'gc_clamp','poly_x','loc_desc', 'stability_3prime', 'complexity'
        ], extrasaction='ignore') # Ignore extra fields not mapped
        writer.writeheader()
        writer.writerows(singles)

def write_txt_report(top10_pairs, filepath):
    if not top10_pairs: return
    with open(filepath, "w", encoding="utf-8") as f:
        f.write("="*80 + "\n")
        f.write("    🏆 TOP 10 DISCOVERED PRIMER PAIRS (Penalty Sorted)    \n")
        f.write("="*80 + "\n\n")
        for rank, pair in enumerate(top10_pairs, 1):
            p1 = pair['p1_data']
            p2 = pair['p2_data']
            ta_info = pair['ta_info']
            f.write(f"Rank #{rank} | Total Penalty Score: {pair['score']:.2f}\n")
            f.write("-" * 60 + "\n")
            f.write(f"Product Size  : {pair['product_size']}\n")
            f.write(f"PCR Condition : Annealing Ta = {ta_info['ta_conservative']}°C -> {ta_info['cycling_suggestion']}\n")
            f.write(f"Heterodimer dG: {pair['dg']:.2f} kcal/mol | 3'-End Dimer bases: {pair['comp_3prime']}\n\n")
            
            f.write(f"FORWARD       : 5'- {p1['seq']} -3'\n")
            f.write(f"  > Location  : {p1['loc_desc']} | Exon Junction: {'Yes' if p1['crosses_exon'] else 'No'}\n")
            f.write(f"  > Length    : {p1['len']} bp | Tm: {p1['tm']:.1f} C | GC: {p1['gc']:.1f}%\n")
            f.write(f"  > 3'-End    : Ends with T? {'Yes' if p1['bases_3prime']['ends_with_T'] else 'No'} | 3'-Stability: {p1['stability_3prime']:.2f} kcal/mol\n")
            f.write(f"  > Sequence  : Complexity: {p1['complexity']:.2f} | GC Clamp: {'Yes' if p1['gc_clamp'] else 'No'} | Max Poly: {p1['poly_x']} | Dinuc: {p1['dinuc_repeat']}\n")
            f.write(f"  > Structure : Hairpin dG: {p1['hp_dg']:.2f} | Homodimer dG: {p1['hm_dg']:.2f} | Palindrome: {'Yes' if p1['has_palin'] else 'No'}\n\n")
            
            f.write(f"REVERSE       : 5'- {p2['seq']} -3'\n")
            f.write(f"  > Location  : {p2['loc_desc']} | Exon Junction: {'Yes' if p2['crosses_exon'] else 'No'}\n")
            f.write(f"  > Length    : {p2['len']} bp | Tm: {p2['tm']:.1f} C | GC: {p2['gc']:.1f}%\n")
            f.write(f"  > 3'-End    : Ends with T? {'Yes' if p2['bases_3prime']['ends_with_T'] else 'No'} | 3'-Stability: {p2['stability_3prime']:.2f} kcal/mol\n")
            f.write(f"  > Sequence  : Complexity: {p2['complexity']:.2f} | GC Clamp: {'Yes' if p2['gc_clamp'] else 'No'} | Max Poly: {p2['poly_x']} | Dinuc: {p2['dinuc_repeat']}\n")
            f.write(f"  > Structure : Hairpin dG: {p2['hp_dg']:.2f} | Homodimer dG: {p2['hm_dg']:.2f} | Palindrome: {'Yes' if p2['has_palin'] else 'No'}\n")
            f.write("="*80 + "\n\n")

# ==========================================
#           HTML GENERATOR
# ==========================================
def generate_report(singles, pairs, filepath, gene_seq, top10_discovered=None):
    
    def get_badge_html(dg_val):
        if dg_val < CONFIG["warn_strict"]: return '<span class="status-badge bg-crit">Critical</span>'
        elif dg_val < CONFIG["warn_weak"]: return '<span class="status-badge bg-weak">⚠️ Weak Dimer</span>'
        else: return '<span class="status-badge bg-safe">✅ Safe / Minimal</span>'
        
    def get_boolean_icon(val):
        return "✅" if val else "❌"

    seq_html = ""
    if gene_seq:
        styles = [None] * len(gene_seq)
        for p in singles:
            if p["start"] != -1:
                css = "highlight-sense" if p["strand"] == "sense" else "highlight-antisense"
                for i in range(p["start"], p["end"]): styles[i] = css
        current_style = None
        for char, style in zip(gene_seq, styles):
            if style != current_style:
                if current_style: seq_html += "</span>"
                if style: seq_html += f'<span class="{style}">'
                current_style = style
            seq_html += char
        if current_style: seq_html += "</span>"
    else: seq_html = "No Gene Sequence Loaded."

    html = f"""<!DOCTYPE html>
    <html lang="en">
    <head>
        <meta charset="UTF-8">
        <title>Master Primer Report</title>
        <style>
            body {{ font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; background: #f4f6f9; color: #333; padding: 20px; }}
            .container {{ max-width: 1400px; margin: 0 auto; background: white; padding: 40px; border-radius: 12px; box-shadow: 0 5px 15px rgba(0,0,0,0.1); }}
            h1 {{ text-align: center; color: #2c3e50; margin-bottom: 10px; }}
            h2 {{ border-left: 5px solid #007bff; padding-left: 15px; margin-top: 40px; background: #eef2f7; padding: 10px 15px; border-radius: 0 5px 5px 0; color: #2c3e50; }}
            .seq-box {{ font-family: 'Consolas', monospace; font-size: 14px; background: #fdfdfd; border: 1px solid #ccc; padding: 15px; word-wrap: break-word; line-height: 1.6; border-radius: 5px; max-height: 400px; overflow-y: auto; }}
            .highlight-sense {{ background-color: #ffd700; color: #000; font-weight: bold; border-bottom: 2px solid #b8860b; }}
            .highlight-antisense {{ background-color: #00d4ff; color: #000; font-weight: bold; border-bottom: 2px solid #008b8b; }}
            table {{ width: 100%; border-collapse: collapse; margin-top: 20px; font-size: 13px; }}
            th {{ background: #343a40; color: white; padding: 10px; text-align: center; }}
            td {{ padding: 10px; border-bottom: 1px solid #dee2e6; text-align: center; }}
            tr:hover {{ background-color: #f8f9fa; }}
            .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(450px, 1fr)); gap: 20px; margin-top: 20px; }}
            .card {{ border: 1px solid #e0e0e0; background: #fff; padding: 15px; border-radius: 8px; box-shadow: 0 2px 4px rgba(0,0,0,0.05); page-break-inside: avoid; }}
            .struct-code {{ background: #1e1e1e; color: #00ff00; font-family: 'Consolas', monospace; padding: 12px; border-radius: 4px; white-space: pre; overflow-x: auto; font-size: 12px; margin-top: 10px; }}
            .status-badge {{ display: inline-block; padding: 6px 12px; border-radius: 6px; color: white; font-weight: bold; font-size: 14px; margin-bottom: 10px; font-family: sans-serif; }}
            .bg-safe {{ background-color: #28a745; }}
            .bg-weak {{ background-color: #fd7e14; }}
            .bg-crit {{ background-color: #dc3545; }}
            .legend {{ font-size: 0.9em; color: #666; margin-bottom: 10px; }}
            .top10-table th {{ background: #17a2b8; }}
            .bio-alert {{ color: #dc3545; font-weight: bold; font-size: 11px; display: block; }}
        </style>
    </head>
    <body>
    <div class="container">
        <h1>🧬 Master Primer Report</h1>
        <p style="text-align:center; color:#777">Generated: {datetime.datetime.now().strftime("%Y-%m-%d %H:%M")}</p>

        <h2>1. Gene Sequence Map</h2>
        <div class="legend">
            <span style="background:#ffd700; padding:2px 5px; font-weight:bold">Yellow</span> = Sense (Forward) | 
            <span style="background:#00d4ff; padding:2px 5px; font-weight:bold">Blue</span> = Anti-Sense (Reverse)
        </div>
        <div class="seq-box">{seq_html}</div>

        <h2>2. Primer Properties (Manual Input)</h2>
        <table>
            <thead>
                <tr>
                    <th>Name</th><th>Sequence</th><th>Loc/Len</th>
                    <th>Tm/GC</th><th>3'-End Stats</th><th>Complexity & Repeats</th>
                    <th>Hairpin dG</th><th>Self-Dimer dG</th>
                </tr>
            </thead>
            <tbody>"""
    
    for p in singles:
        bio_alerts = []
        if p['bases_3prime']['ends_with_T']: bio_alerts.append("Ends w/ T")
        if p['has_palin']: bio_alerts.append("Palindrome")
        if p['complexity'] < CONFIG['discovery']['min_complexity']: bio_alerts.append("Low Complexity")
        
        alerts_html = "".join([f'<span class="bio-alert">⚠️ {a}</span>' for a in bio_alerts])
        
        html += f"""<tr>
            <td><b>{p['name']}</b><br>{alerts_html}</td>
            <td style="font-family:monospace; text-align:left; font-size:14px;">{p['seq']}</td>
            <td>{p['loc_desc']}<br><small>{p['len']} bp</small></td>
            <td>{p['tm']:.1f}°C<br><small>{p['gc']:.1f}%</small></td>
            <td>Clamp: {get_boolean_icon(p['gc_clamp'])}<br><small>dG: {p['stability_3prime']:.2f}</small></td>
            <td>Cmplx: {p['complexity']:.2f}<br><small>MaxPoly: {p['poly_x']} | Dinuc: {p['dinuc_repeat']}</small></td>
            <td style="color:{p['hp_color']}; font-weight:bold">{p['hp_dg']:.2f}</td>
            <td style="color:{p['hm_color']}; font-weight:bold">{p['hm_dg']:.2f}</td>
        </tr>"""

    html += """</tbody></table>
        
        <h2>3. Pair Summary & PCR Conditions (Manual Input)</h2>
        <table>
            <thead>
                <tr>
                    <th>Pair (P1 + P2)</th>
                    <th>Product Size</th>
                    <th>PCR Cycling Protocol</th>
                    <th>Heterodimer dG</th>
                    <th>3'-End Cross Dimer</th>
                </tr>
            </thead>
            <tbody>"""
    
    if pairs:
        for pair in pairs:
            ta_info = pair['ta_info']
            html += f"""<tr>
                <td><b>{pair['p1']}</b> + <b>{pair['p2']}</b></td>
                <td style="font-weight:bold; color:#007bff">{pair['product_size']}</td>
                <td>
                    <b>Ta: {ta_info['ta_conservative']}°C</b><br>
                    <small style="color:#666">{ta_info['cycling_suggestion']}</small>
                </td>
                <td style="color:{pair['color']}; font-weight:bold">{pair['dg']:.2f}</td>
                <td style="color:{'#dc3545' if pair['comp_3prime']>=2 else '#28a745'}">{pair['comp_3prime']} bases overlap</td>
            </tr>"""
    else:
        html += "<tr><td colspan='5'>No pairs formed (Single primer only?)</td></tr>"
    html += "</tbody></table>"

    for title, key_dg, key_tm, key_struct, key_color, is_pair in [
        ("4. Hairpin Analysis", "hp_dg", "hp_tm", "hp_struct", "hp_color", False),
        ("5. Self-Dimer (Homodimer) Analysis", "hm_dg", "hm_tm", "hm_struct", "hm_color", False),
        ("6. Cross-Dimer (Heterodimer) Analysis", "dg", "tm", "struct", "color", True)
    ]:
        html += f"<h2>{title}</h2><div class='grid'>"
        items = pairs if is_pair else singles
        for item in items:
            name = f"{item['p1']} + {item['p2']}" if is_pair else item['name']
            badge = get_badge_html(item[key_dg])
            html += f"""<div class="card" style="border-top: 4px solid {item[key_color]}">
                <h4>{name}</h4>
                {badge}
                <div>dG: <b>{item[key_dg]:.2f}</b> | Tm: {item[key_tm]:.1f}°C</div>
                <div class="struct-code">{item[key_struct] if item[key_struct] else "No Structure Formed"}</div>
            </div>"""
        html += "</div>"

    if top10_discovered:
        html += """
        <h2>7. 🏆 Top 10 Discovered Primer Pairs (Algorithmic Suggestion)</h2>
        <p style="color: #555;"><i>* Ranked by Penalty Score. Evaluates Tm, GC, Dimers, GC Clamps, Poly-X runs, 3' Stability, Complexity, and Palindromes.</i></p>
        <table class="top10-table">
            <thead>
                <tr>
                    <th>Rank</th><th>Fwd Sequence / Metrics</th><th>Rev Sequence / Metrics</th>
                    <th>PCR Info</th>
                    <th>Hetero dG</th><th>Total Penalty</th>
                </tr>
            </thead>
            <tbody>"""
        
        for rank, pair in enumerate(top10_discovered, 1):
            p1 = pair['p1_data']
            p2 = pair['p2_data']
            ta_info = pair['ta_info']
            html += f"""<tr>
                <td><b style="font-size:18px;">#{rank}</b></td>
                <td style="text-align:left;">
                    <span style="font-family:monospace; color:#b8860b; font-size:14px;"><b>F:</b> {p1['seq']}</span><br>
                    <small style="color:#555">Tm:{p1['tm']:.1f}°C | GC:{p1['gc']:.1f}% | 3'dG:{p1['stability_3prime']:.1f} | Cmplx:{p1['complexity']:.2f}</small>
                </td>
                <td style="text-align:left;">
                    <span style="font-family:monospace; color:#008b8b; font-size:14px;"><b>R:</b> {p2['seq']}</span><br>
                    <small style="color:#555">Tm:{p2['tm']:.1f}°C | GC:{p2['gc']:.1f}% | 3'dG:{p2['stability_3prime']:.1f} | Cmplx:{p2['complexity']:.2f}</small>
                </td>
                <td>
                    <b>{pair['product_size']}</b><br>
                    <small>Ta: {ta_info['ta_conservative']}°C</small>
                </td>
                <td style="color:{pair['color']}; font-weight:bold">{pair['dg']:.2f}</td>
                <td style="font-weight:bold; color:#dc3545; font-size:16px;">{pair['score']:.2f}</td>
            </tr>"""
            
        html += "</tbody></table>"

   
    # =========================================================
        # 🔴 سکشن ۸: آنالیز دقیق (Deep Dive) روی ۴ جفت برتر الگوریتم
        # =========================================================
    top4_pairs = top10_discovered[:4]
    if top4_pairs:
        html += """
        <h2>8. 🔬 Deep Dive: Detailed Analysis of Top 4 Discovered Pairs</h2>
        <p style="color: #555;"><i>* Comprehensive structural breakdown (Hairpins, Homodimers, Heterodimers) and PCR conditions for the absolute best algorithmic candidates.</i></p>
        """

        for rank, pair in enumerate(top4_pairs, 1):
            p1 = pair['p1_data']
            p2 = pair['p2_data']
            # 🔴 تولید نقشه توالی برش‌خورده مخصوص این جفت
            start_idx = max(0, p1['start'] - 30)
            end_idx = min(len(gene_seq), p2['end'] + 30)
            
            mini_styles = [None] * len(gene_seq)
            for i in range(p1['start'], p1['end']): mini_styles[i] = "highlight-sense"
            for i in range(p2['start'], p2['end']): mini_styles[i] = "highlight-antisense"
            
            mini_html = ""
            curr_style = None
            for i in range(start_idx, end_idx):
                char = gene_seq[i]
                style = mini_styles[i]
                if style != curr_style:
                    if curr_style: mini_html += "</span>"
                    if style: mini_html += f'<span class="{style}">'
                    curr_style = style
                mini_html += char
            if curr_style: mini_html += "</span>"

            # سپس در متغیر HTML مربوط به همان باکس، این را تزریق کنید:
            html += f"""
                <div style="background:#fff; border:1px solid #ccc; padding:15px; margin-top:15px; border-radius:5px;">
                    <h4>📍 Amplicon Sequence Map (Zoomed)</h4>
                    <div class="seq-box" style="max-height:150px;">{mini_html}</div>
                </div>
            """
            # ساخت یک باکس مجزا برای هر جفت از ۴ جفت برتر
            html += f"""
            <div style="background: #fdfdfe; border: 2px solid #17a2b8; border-radius: 8px; padding: 20px; margin-top: 30px; box-shadow: 0 4px 8px rgba(23,162,184,0.1);">
                <h3 style="margin-top:0; color:#17a2b8; border-bottom: 2px solid #eef2f7; padding-bottom:10px;">
                    🏆 Rank #{rank} Discovered Pair Analysis
                </h3>
                
                <h4 style="color:#343a40;">A. PCR Summary & Cross-Dimer (Heterodimer)</h4>
                <div class='grid'>
                    <div class="card" style="border-top: 4px solid #007bff">
                        <h4>PCR Conditions & Sizing</h4>
                        <div>Product Size: <b style="color:#007bff; font-size:16px;">{pair['product_size']}</b></div>
                        <div>Annealing Ta: <b>{pair['ta_info']['ta_conservative']}°C</b></div>
                        <div style="font-size:13px; color:#555; margin-top:8px; padding:5px; background:#f4f6f9; border-radius:4px;">
                            {pair['ta_info']['cycling_suggestion']}
                        </div>
                    </div>
                    <div class="card" style="border-top: 4px solid {pair['color']}">
                        <h4>Cross-Dimer (Fwd + Rev)</h4>
                        {get_badge_html(pair['dg'])}
                        <div>dG: <b>{pair['dg']:.2f}</b> kcal/mol | Tm: {pair['tm']:.1f}°C</div>
                        <div class="struct-code">{pair['struct'] if pair['struct'] else "No Structure Formed"}</div>
                    </div>
                </div>

                <h4 style="color:#b8860b; margin-top:25px;">B. Forward Primer (5'- {p1['seq']} -3')</h4>
                <div class='grid'>
                    <div class="card" style="border-top: 4px solid {p1['hp_color']}">
                        <h4>Hairpin</h4>
                        {get_badge_html(p1['hp_dg'])}
                        <div>dG: <b>{p1['hp_dg']:.2f}</b> | Tm: {p1['hp_tm']:.1f}°C</div>
                        <div class="struct-code">{p1['hp_struct'] if p1['hp_struct'] else "No Structure Formed"}</div>
                    </div>
                    <div class="card" style="border-top: 4px solid {p1['hm_color']}">
                        <h4>Self-Dimer (Homodimer)</h4>
                        {get_badge_html(p1['hm_dg'])}
                        <div>dG: <b>{p1['hm_dg']:.2f}</b> | Tm: {p1['hm_tm']:.1f}°C</div>
                        <div class="struct-code">{p1['hm_struct'] if p1['hm_struct'] else "No Structure Formed"}</div>
                    </div>
                </div>

                <h4 style="color:#008b8b; margin-top:25px;">C. Reverse Primer (5'- {p2['seq']} -3')</h4>
                <div class='grid'>
                    <div class="card" style="border-top: 4px solid {p2['hp_color']}">
                        <h4>Hairpin</h4>
                        {get_badge_html(p2['hp_dg'])}
                        <div>dG: <b>{p2['hp_dg']:.2f}</b> | Tm: {p2['hp_tm']:.1f}°C</div>
                        <div class="struct-code">{p2['hp_struct'] if p2['hp_struct'] else "No Structure Formed"}</div>
                    </div>
                    <div class="card" style="border-top: 4px solid {p2['hm_color']}">
                        <h4>Self-Dimer (Homodimer)</h4>
                        {get_badge_html(p2['hm_dg'])}
                        <div>dG: <b>{p2['hm_dg']:.2f}</b> | Tm: {p2['hm_tm']:.1f}°C</div>
                        <div class="struct-code">{p2['hm_struct'] if p2['hm_struct'] else "No Structure Formed"}</div>
                    </div>
                </div>
            </div>
            """
    html += "</div></body></html>"
    with open(filepath, "w", encoding="utf-8") as f: f.write(html)


# ==========================================
#              MAIN
# ==========================================
def main():
    print("--- Starting Master Analysis ---")
    out_dir = Path(CONFIG["output_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    
    calc = PrimerCalculator(CONFIG)
    singles = [calc.analyze_primer_full(n, s) for n, s in CONFIG["primers"].items()]
    pairs = [calc.analyze_pair(p1, p2) for p1, p2 in combinations(singles, 2)] if len(singles) > 1 else []
    
    # خروجی گرفتن برای پرایمرهای وارد شده دستی
    fasta_file = out_dir / CONFIG["fasta_filename"]
    csv_file = out_dir / CONFIG["csv_filename"]
    export_primers_fasta(singles, fasta_file)
    export_to_csv(singles, csv_file)
    print(f"📥 Exported Fasta to {fasta_file.name} & CSV to {csv_file.name}")

    discoverer = PrimerDiscoverer(calc, CONFIG)
    top10_discovered = discoverer.discover_top_primers()

    if top10_discovered:
        print("\n🏆 TOP 10 BEST DISCOVERED PRIMER PAIRS:")
        print(f"{'Rank':<5} | {'Fwd Sequence':<25} | {'Rev Sequence':<25} | {'Size':<8} | {'Score'}")
        print("-" * 80)
        for rank, pair in enumerate(top10_discovered, 1):
            print(f"#{rank:<4} | {pair['p1_data']['seq']:<25} | {pair['p2_data']['seq']:<25} | {pair['product_size']:<8} | {pair['score']:.2f}")
        
        txt_report_file = out_dir / CONFIG["top10_filename"]
        write_txt_report(top10_discovered, txt_report_file)
        print(f"\n📄 Top 10 Text Report saved to: {txt_report_file}")

    report_file = out_dir / CONFIG["filename"]
    generate_report(singles, pairs, report_file, calc.gene_seq, top10_discovered)
    print(f"✅ HTML Master Report saved to: {report_file}")

if __name__ == "__main__":
    main()