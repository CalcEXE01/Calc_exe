import streamlit as st
import pandas as pd
import re
from io import BytesIO

st.set_page_config(page_title="Расчёт формул минералов (EPMA / IMA)", page_icon="💎", layout="wide")

ELEMENT_PHYSICS = {
    'Cs': (132.91, 1, 1.67), 'Rb': (85.47, 1, 1.52), 'K': (39.10, 1, 1.38), 'Na': (22.99, 1, 1.02),
    'Li': (6.94, 1, 0.76), 'Ba': (137.33, 2, 1.35), 'Pb': (207.20, 2, 1.19), 'Sr': (87.62, 2, 1.18),
    'Ca': (40.08, 2, 1.00), 'Eu': (151.96, 2, 1.17), 'La': (138.91, 3, 1.03), 'Ce': (140.12, 3, 1.01),
    'Pr': (140.91, 3, 0.99), 'Nd': (144.24, 3, 0.98), 'Sm': (150.36, 3, 0.96), 'Gd': (157.25, 3, 0.94),
    'Tb': (158.93, 3, 0.92), 'Dy': (162.50, 3, 0.91), 'Y': (88.91, 3, 0.90), 'Ho': (164.93, 3, 0.90),
    'Er': (167.26, 3, 0.89), 'Tm': (168.93, 3, 0.88), 'Yb': (173.05, 3, 0.87), 'Lu': (174.97, 3, 0.86),
    'Bi': (208.98, 3, 1.03), 'Th': (232.04, 4, 0.94), 'U': (238.03, 4, 0.89), 'Mn': (54.94, 2, 0.83),
    'Fe': (55.85, 2, 0.78), 'Fe2+': (55.85, 2, 0.78), 'Cd': (112.41, 2, 0.95), 'Zn': (65.38, 2, 0.74),
    'Co': (58.93, 2, 0.745), 'Cu': (63.55, 2, 0.73), 'Mg': (24.31, 2, 0.72), 'Ni': (58.69, 2, 0.69),
    'Sc': (44.96, 3, 0.745), 'In': (114.82, 3, 0.80), 'Zr': (91.22, 4, 0.72), 'Hf': (178.49, 4, 0.71),
    'Sn': (118.71, 4, 0.69), 'Cr': (52.00, 3, 0.615), 'V': (50.94, 3, 0.64), 'Ga': (69.72, 3, 0.62),
    'Ti': (47.87, 4, 0.605), 'Nb': (92.91, 5, 0.64), 'Ta': (180.95, 5, 0.64), 'Mo': (95.95, 6, 0.59),
    'W': (183.84, 6, 0.60), 'Al': (26.98, 3, 0.535), 'Fe3+': (55.85, 3, 0.49), 'Ge': (72.63, 4, 0.53),
    'As': (74.92, 3, 0.58), 'Sb': (121.76, 3, 0.76), 'Ag': (107.87, 1, 1.15), 'Au': (196.97, 1, 1.37),
    'Hg': (200.59, 2, 1.02), 'Tl': (204.38, 1, 1.50), 'Te': (127.60, -2, 2.21), 'Se': (78.97, -2, 1.98),
    'Be': (9.01, 2, 0.27), 'Si': (28.09, 4, 0.40), 'P': (30.97, 5, 0.38),
    'B': (10.81, 3, 0.11), 'C': (12.011, 4, 0.15), 'S': (32.06, -2, 1.84),
    'O': (15.999, -2, 1.40), 'F': (18.998, -1, 1.33), 'Cl': (35.45, -1, 1.81), 'H': (1.008, 1, 0.10),
    'Al(VI)': (26.98, 3, 0.535), 'Al(IV)': (26.98, 3, 0.390)
}

EXOTIC_GROUPS = {'Coronadite', 'Spinel-Post-spinel', 'Wadsleyite', 'Baddeleyite'}
EXOTIC_NAMES = {
    'Liebermannite', 'Lingunite', 'Kokchetavite', 'Kumdykolite', 'Stöfflerite', 'Stofflerite',
    'Dmisteinbergite', 'Svyatoslavite', 'Coesite', 'Stishovite', 'Seifertite', 'Xiexiandeite',
    'Cristobalite', 'Tridymite', 'Indialite', 'Ferroindialite', 'Bridgmanite', 'Hiroseite',
    'Davemaoite', 'Akimotoite', 'Hemleyite', 'Ringwoodite', 'Poirierite', 'Majorite', 'Reidite',
    'Ohtaniite', 'Elgoresyite', 'Donwilhelmsite', 'Zagamiite', 'Akaogiite', 'Riesite', 'Srilankite',
    'Tuite', 'Vestaite', 'Tschaunerite', 'Feiite', 'Liuite', 'Wangdaodeite', 'Chenmingite', 'Xieite',
    'Maohokite', 'Röntgenite-(Ce)', 'Rontgenite-(Ce)', 'Röntgenite-(La)', 'Rontgenite-(Nd)',
    'Esseneite', 'Kushiroite', 'Davisite', 'Grossmanite'
}

def get_ionic_potential(el):
    return (ELEMENT_PHYSICS[el][1] / ELEMENT_PHYSICS[el][2]) if el in ELEMENT_PHYSICS else 5.0
def parse_component(col_name):
    name = str(col_name).strip()
    if name in ['F', 'Cl']:
        return {'type': 'halogen', 'element': name, 'mw': ELEMENT_PHYSICS[name][0], 'cat': 0, 'ox': 0}
    if name in ELEMENT_PHYSICS and name not in ['O', 'H', 'F', 'Cl']:
        return {'type': 'element', 'element': name, 'mw': ELEMENT_PHYSICS[name][0], 'cat': 1, 'ox': 0}
    parts = re.findall(r'([A-Z][a-z]?)(\d*)', name)
    if not parts: return None
    mw, cat_el, cat_count, ox_count = 0.0, None, 0, 0
    for el, count_str in parts:
        if el not in ELEMENT_PHYSICS: return None
        count = int(count_str) if count_str else 1
        mw += ELEMENT_PHYSICS[el][0] * count
        if el == 'O': ox_count = count
        else: cat_el, cat_count = el, count
    if ox_count == 0 or cat_el is None: return None
    return {'type': 'oxide', 'element': cat_el, 'mw': mw, 'cat': cat_count, 'ox': ox_count}

def parse_ima_formula(chem_str, min_name=""):
    s = str(chem_str).strip()
    if min_name == 'Chamosite':
        s = 'Fe^2+^_5_Al(AlSi_3_O_10_)(OH)_8_'
    elif min_name == 'Zinnwaldite':
        s = 'KLiFe^2+^Al(AlSi_3_O_10_)F_2_'

    if any(bad in s for bad in ['·', 'x', 'y', '&lt;', '&gt;', 'N^3-^', 'C_2_']):
        return None
    if re.search(r'[0-9]-[0-9]', s):
        return None
        
    clean = re.sub(r'\^[^^]+\^', '', s)
    clean = re.sub(r'\[box\](_\d*\.?\d*_)?', '', clean)
    clean = clean.replace('_', '').replace('[', '(').replace(']', ')')
    for _ in range(3):
        clean = re.sub(r'\(([A-Z][a-z]?),[^()]+\)', r'\1', clean)
    if ',' in clean: return None
    
    for _ in range(5):
        if '(' not in clean: break
        def repl(m):
            inner, mult_str = m.group(1), m.group(2)
            mult = float(mult_str) if mult_str else 1.0
            return re.sub(r'([A-Z][a-z]?)(\d*\.?\d*)', 
                          lambda em: f"{em.group(1)}{(float(em.group(2)) if em.group(2) else 1.0) * mult:g}", inner)
        clean = re.sub(r'\(([^()]+)\)(\d*\.?\d*)', repl, clean)

    if '(' in clean or ')' in clean: return None
    tokens = re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)', clean)
    if not tokens: return None

    counts = {}
    for el, num in tokens:
        if el not in ELEMENT_PHYSICS: return None
        counts[el] = counts.get(el, 0.0) + (float(num) if num else 1.0)

    if 'B' in counts: return None
    ox_total, h_total = counts.get('O', 0.0), counts.get('H', 0.0)
    f_cl_total = counts.get('F', 0.0) + counts.get('Cl', 0.0)
    s_se_te_total = counts.get('S', 0.0) + counts.get('Se', 0.0) + counts.get('Te', 0.0)

    if ox_total == 0:
        if any(el in counts for el in ['F', 'Cl', 'H', 'O']):
            return None
        return {
            'is_sulfide': True,
            'all_atoms': counts,
            'sum_atoms': sum(counts.values()),
            's_count': s_se_te_total,
            'heavy_cats': {k: v for k, v in counts.items() if k not in ['S', 'Se', 'Te']},
            'light_cats': {},
            'sum_heavy_cat': sum(v for k, v in counts.items() if k not in ['S', 'Se', 'Te']),
            'neg_charge': s_se_te_total * 2.0,
            'oh_apfu': 0.0, 'f_apfu': 0.0
        }

    anhydrous_ox = (ox_total - h_total) if (ox_total - h_total) > 0 else ox_total
    neg_charge = anhydrous_ox * 2.0 + h_total * 1.0 + f_cl_total * 1.0
    cations = {el: cnt for el, cnt in counts.items() if el not in ['O', 'H', 'F', 'Cl']}
    light_cats = {el: cnt for el, cnt in cations.items() if el in ['Be', 'C', 'Li']}
    heavy_cats = {el: cnt for el, cnt in cations.items() if el not in ['Be', 'C', 'Li']}
    
    if not heavy_cats or neg_charge <= 0: return None
    return {
        'is_sulfide': False,
        'heavy_cats': heavy_cats, 'light_cats': light_cats,
        'sum_heavy_cat': sum(heavy_cats.values()), 'neg_charge': neg_charge,
        'oh_apfu': h_total, 'f_apfu': counts.get('F', 0.0)
    }
@st.cache_data
def load_and_index_ima(db_source):
    try:
        ima_db = pd.read_csv(db_source)
        if len(ima_db.columns) < 2:
            db_source.seek(0)
            ima_db = pd.read_csv(db_source, sep=';')
    except Exception:
        ima_db = pd.read_excel(db_source)

    name_col = 'mineral_name_plain' if 'mineral_name_plain' in ima_db.columns else ima_db.columns[0]
    chem_col = next((c for c in ima_db.columns if 'chem' in c.lower()), ima_db.columns[2])
    grp_col  = 'structural_groupname' if 'structural_groupname' in ima_db.columns else None
    stat_col = 'ima_status' if 'ima_status' in ima_db.columns else None

    models = []
    has_zinnwaldite = False
    for _, row in ima_db.iterrows():
        if pd.isna(row[chem_col]): continue
        m_name = str(row[name_col]).strip()
        if stat_col and pd.notna(row[stat_col]):
            if not any(st_val in str(row[stat_col]) for st_val in ['Approved', 'Grandfathered']) and m_name != 'Zinnwaldite':
                continue
        m_info = parse_ima_formula(row[chem_col], m_name)
        if not m_info: continue
        max_limit = 35.0 if m_info.get('is_sulfide') else 14.0
        check_val = m_info['sum_atoms'] if m_info.get('is_sulfide') else m_info['sum_heavy_cat']
        if 1.0 <= check_val <= max_limit:
            if m_name == 'Zinnwaldite': has_zinnwaldite = True
            grp = str(row[grp_col]).strip() if grp_col else 'Other'
            if grp in ['nan', '', 'None', 'Not in a structural group']: grp = 'Other'
            main_grp = grp.split('|')[0]
            if any(x in m_name for x in ['Parisite', 'Synchysite', 'Röntgenite', 'Rontgenite', 'Bastnäsite', 'Bastnasite']):
                main_grp = 'Bastnäsite'
            m_info['name'] = m_name
            m_info['group'] = main_grp
            m_info['is_exotic'] = (m_name in EXOTIC_NAMES) or (main_grp in EXOTIC_GROUPS)
            models.append(m_info)

    if not has_zinnwaldite:
        z_mod = parse_ima_formula('KLiFe^2+^Al(AlSi_3_O_10_)F_2_', 'Zinnwaldite')
        z_mod.update({'name': 'Zinnwaldite', 'group': 'Mica', 'is_exotic': False})
        models.append(z_mod)
    return models

def match_mineral_from_ima(models, cat_row, total_pos_charge, f_raw_mol=0.0, meas_wt_sum=100.0, include_exotic=False):
    tot_c = cat_row.sum()
    if tot_c == 0: return None
    major_els = {el for el, val in cat_row.items() if val / tot_c > 0.095}
    f_wt_approx = f_raw_mol * 18.998
    
    norm_22_pre = 22.0 / total_pos_charge
    oct_deficit_22 = 3.0 - (tot_c * norm_22_pre - sum(cat_row.get(e, 0.0) * norm_22_pre for e in ['K', 'Na', 'Ca', 'Ba', 'Cs', 'Rb']) - 4.0)
    is_probable_li_mica = (f_wt_approx >= 2.0) and (oct_deficit_22 > 0.35)
    
    ree_set = {'La', 'Ce', 'Pr', 'Nd', 'Sm', 'Gd', 'Dy', 'Y'}
    iso_families = [
        ree_set, {'Mg', 'Fe', 'Mn', 'Zn', 'Co'}, {'Ca', 'Sr', 'Ba', 'Pb'},
        {'Na', 'K', 'Rb', 'Cs'}, {'Nb', 'Ta'}, {'Zr', 'Hf'}, {'Al', 'Cr', 'Sc', 'Ga'}, {'Ti', 'Sn'}
    ]
    
    def get_family(el, allow_ca_ree=False, is_garnet=False):
        if is_garnet and el in {'Fe', 'Mg', 'Mn', 'Ca'}: return {'Fe', 'Mg', 'Mn', 'Ca'}
        if allow_ca_ree and (el == 'Ca' or el in ree_set): return {'Ca', 'Sr', 'Ba', 'Pb'} | ree_set
        for fam in iso_families:
            if el in fam: return fam
        return {el}

    candidates = []
    for mod in models:
        if mod.get('is_sulfide'): continue
        req_els = set(mod['heavy_cats'].keys())
        allow_ca_ree = (('Ca' in req_els) != bool(req_els & ree_set))
        is_garnet = (mod['group'] == 'Garnet')
        
        if mod['f_apfu'] == 0 and mod['oh_apfu'] == 0 and f_wt_approx > 0.5: continue
        if ('C' in mod['light_cats'] or 'Be' in mod['light_cats']) and meas_wt_sum > 92.0: continue
        if 'C' in mod['light_cats'] and 'Si' in major_els: continue
        if 'Be' in mod['light_cats'] and not {'Si', 'Al'}.issubset(major_els): continue
        if 'Li' in mod['light_cats']:
            has_rb_cs = (cat_row.get('Rb', 0.0) + cat_row.get('Cs', 0.0)) > 0.001
            if f_wt_approx < 2.0 and not has_rb_cs: continue

        allowed_els = set()
        for r_el in req_els: allowed_els |= get_family(r_el, allow_ca_ree, is_garnet)
        if not major_els.issubset(allowed_els): continue
        if mod['f_apfu'] >= 0.5 and f_raw_mol == 0: continue

        not_dominant = False
        for req_el in req_els:
            fam = get_family(req_el, allow_ca_ree, is_garnet)
            max_in_fam = max((cat_row.get(e, 0.0) for e in fam), default=0.0)
            if max_in_fam == 0 or (len(fam) > 1 and cat_row.get(req_el, 0.0) < max_in_fam * 0.95):
                not_dominant = True
                break
        if not_dominant: continue

        light_charge = sum(cnt * ELEMENT_PHYSICS[el][1] for el, cnt in mod['light_cats'].items())
        eff_neg_charge = mod['neg_charge'] - light_charge
        if eff_neg_charge <= 0: continue

        norm = eff_neg_charge / total_pos_charge
        cat_error = abs(tot_c * norm - mod['sum_heavy_cat']) / mod['sum_heavy_cat']
        if cat_error > 0.075: continue

        h2o_theo = ((mod['oh_apfu'] / 2.0) / norm) * 18.015
        co2_theo = (mod['light_cats'].get('C', 0.0) / norm) * 44.01
        beo_theo = (mod['light_cats'].get('Be', 0.0) / norm) * 25.011
        li2o_theo = ((mod['light_cats'].get('Li', 0.0) / 2.0) / norm) * 29.88
        o_eq_theo = f_wt_approx * 0.42107 if f_wt_approx >= 0.05 else 0.0
        
        expected_total = meas_wt_sum + h2o_theo + co2_theo + beo_theo + li2o_theo - o_eq_theo
        min_tot = 82.0 if (h2o_theo + co2_theo + beo_theo + li2o_theo) == 0 else 92.0
        if not (min_tot <= expected_total <= 107.0): continue

        prop_error, species_error = 0.0, 0.0
        for req_el, req_cnt in mod['heavy_cats'].items():
            fam = get_family(req_el, allow_ca_ree, is_garnet)
            meas_iso = sum(cat_row.get(e, 0.0) * norm for e in fam)
            meas_exact = cat_row.get(req_el, 0.0) * norm
            prop_error += abs(meas_iso - req_cnt) / mod['sum_heavy_cat']
            species_error += abs(meas_exact - req_cnt) / mod['sum_heavy_cat']

        li_bonus = -0.08 if (is_probable_li_mica and 'Li' in mod['light_cats']) else 0.0
        exotic_penalty = 0.0 if (include_exotic or not mod['is_exotic']) else 0.50
        grp_bonus = -0.01 if mod['group'] != 'Other' else 0.0
        score = cat_error * 2.5 + prop_error + species_error * 0.3 + len(req_els) * 0.015 + grp_bonus + exotic_penalty + li_bonus
        candidates.append((score, mod, norm))

    if not candidates: return None
    candidates.sort(key=lambda x: x[0])
    best_score, best_mod, best_norm = candidates[0]

    normal_poly, exotic_poly = [best_mod['name']], []
    for sc, m, _ in candidates[1:]:
        if m['heavy_cats'] == best_mod['heavy_cats'] and m['neg_charge'] == best_mod['neg_charge']:
            if m['is_exotic'] and not include_exotic:
                if m['name'] not in exotic_poly: exotic_poly.append(m['name'])
            elif abs(sc - best_score) < 0.005:
                if m['name'] not in normal_poly: normal_poly.append(m['name'])

    final_mod = best_mod.copy()
    if len(normal_poly) > 1:
        final_mod['name'] = " / ".join(normal_poly)
    final_mod['exotic_alternatives'] = exotic_poly
    return (final_mod, best_norm)
def match_sulfide_from_ima(models, el_mol_row, include_exotic=False):
    tot_atoms = el_mol_row.sum()
    if tot_atoms == 0: return None
    major_els = {el for el, val in el_mol_row.items() if val / tot_atoms > 0.055}
    
    sulf_families = [
        {'Zn', 'Fe', 'Cd', 'Mn', 'Hg'},
        {'Cu', 'Ag'},
        {'Sb', 'As', 'Bi'},
        {'Fe', 'Co', 'Ni'},
        {'S', 'Se', 'Te'}
    ]
    def get_sulf_family(el):
        for fam in sulf_families:
            if el in fam: return fam
        return {el}

        # Перебор сверхструктурных политипов пирротина Fe(n-1)Sn с минимальным отклонением дефицита железа
    fe_grp = sum(el_mol_row.get(e, 0.0) for e in ['Fe', 'Co', 'Ni', 'Mn'])
    s_m = el_mol_row.get('S', 0.0)
    if s_m > 0 and fe_grp > 0 and (fe_grp + s_m) / tot_atoms > 0.95 and 0.80 <= (fe_grp / s_m) <= 1.02:
        polytypes = [
            ('Troilite-2C (FeS)', 1, 1),
            ('Pyrrhotite-6C (Fe11S12)', 11, 12),
            ('Pyrrhotite-11C (Fe10S11)', 10, 11),
            ('Pyrrhotite-5C (Fe9S10)', 9, 10),
            ('Pyrrhotite-4C (Fe7S8)', 7, 8),
            ('Pyrrhotite (Fe6S7)', 6, 7),
        ]
        best_poly = None
        min_fe_diff = 999.0
        for p_name, ideal_fe, s_atoms in polytypes:
            fe_calc = (fe_grp / s_m) * s_atoms
            # Относительное отклонение от идеального заполнения катионной подрешётки (n-1)
            rel_diff = abs(fe_calc - ideal_fe) / ideal_fe
            if rel_diff < min_fe_diff:
                min_fe_diff = rel_diff
                best_poly = (p_name, s_atoms)
        
        p_label, s_norm_atoms = best_poly
        return ({'name': p_label, 'group': 'Pyrrhotite', 'is_sulfide': True, 's_count': float(s_norm_atoms)}, float(s_norm_atoms) / s_m)

    candidates = []
    for mod in models:
        if not mod.get('is_sulfide'): continue
        req_els = set(mod['all_atoms'].keys())
        
        allowed_els = set()
        for r_el in req_els: allowed_els |= get_sulf_family(r_el)
        if not major_els.issubset(allowed_els): continue

        not_dom = False
        for r_el in req_els:
            fam = get_sulf_family(r_el)
            max_f = max((el_mol_row.get(e, 0.0) for e in fam), default=0.0)
            if max_f == 0 or (len(fam) > 1 and el_mol_row.get(r_el, 0.0) < max_f * 0.90):
                not_dom = True
                break
        if not_dom: continue

        norm = mod['sum_atoms'] / tot_atoms
        prop_error = 0.0
        for r_el, r_cnt in mod['all_atoms'].items():
            fam = get_sulf_family(r_el)
            meas_iso = sum(el_mol_row.get(e, 0.0) * norm for e in fam)
            prop_error += abs(meas_iso - r_cnt) / mod['sum_atoms']
            
        if prop_error > 0.075: continue

        exotic_penalty = 0.0 if (include_exotic or not mod['is_exotic']) else 0.50
        grp_bonus = -0.01 if mod['group'] != 'Other' else 0.0
        score = prop_error + len(req_els) * 0.012 + grp_bonus + exotic_penalty
        candidates.append((score, mod, norm))

    if not candidates: return None
    candidates.sort(key=lambda x: x[0])
    best_score, best_mod, best_norm = candidates[0]

    poly_names = [best_mod['name']]
    for sc, m, _ in candidates[1:]:
        if abs(sc - best_score) < 0.005 and m['all_atoms'] == best_mod['all_atoms'] and not m['is_exotic']:
            if m['name'] not in poly_names: poly_names.append(m['name'])

    final_mod = best_mod.copy()
    if len(poly_names) > 1:
        final_mod['name'] = " / ".join(poly_names)
    return (final_mod, best_norm)

def split_al_coordination(apfu_dict, t_total=4.0):
    res = apfu_dict.copy()
    al_tot = res.pop('Al', 0.0)
    si = res.get('Si', 0.0)
    al_iv = min(al_tot, max(0.0, t_total - si))
    al_vi = max(0.0, al_tot - al_iv)
    if al_vi > 0: res['Al(VI)'] = al_vi
    if al_iv > 0: res['Al(IV)'] = al_iv
    return res

st.title("💎 Калькулятор кристаллохимических формул минералов (EPMA / IMA)")
st.markdown("Пакетная обработка микрозондовых анализов (силикаты, оксиды, карбонаты, фосфаты и сульфиды): диагностика видов по базе IMA/RRUFF и расчёт формул.")

with st.sidebar:
    st.header("⚙️ Параметры расчёта")
    include_exotic = st.checkbox("Включать полиморфы ВД / ВТ в основной поиск (Indialite, Coesite и др.)", value=False)
    st.divider()
    st.subheader("База минералов IMA")
    custom_db = st.file_uploader("Загрузить обновлённый CSV из RRUFF (необязательно)", type=["csv", "xlsx"])

try:
    db_path = custom_db if custom_db is not None else "ima_database.csv"
    all_models = load_and_index_ima(db_path)
    st.sidebar.success(f"База IMA активна ({len(all_models)} моделей)")
except Exception:
    st.error("Файл `ima_database.csv` не найден в репозитории. Загрузите CSV-файл базы RRUFF на боковой панели слева.")
    st.stop()

uploaded_file = st.file_uploader("📂 Загрузите Excel-файл с результатами микрозондового анализа (.xlsx)", type=["xlsx", "xls"])
if uploaded_file is not None:
    raw_df = pd.read_excel(uploaded_file, header=None)
    new_headers = [
        str(raw_df.iloc[1, i]).strip() if str(raw_df.iloc[1, i]).strip() not in ['nan', ''] else str(raw_df.iloc[0, i]).strip()
        for i in range(raw_df.shape[1])
    ]
    df = raw_df.iloc[2:].copy()
    df.columns = new_headers
    df.dropna(subset=['Spectrum'], inplace=True)
    df.reset_index(drop=True, inplace=True)

    mol_amounts, cat_amounts, ox_amounts, hal_amounts = [pd.DataFrame(index=df.index) for _ in range(4)]
    el_amounts = pd.DataFrame(index=df.index)
    comp_info_map, raw_wt_sum = {}, pd.Series(0.0, index=df.index)

    for col in df.columns:
        info = parse_component(col)
        if info:
            clean_col = pd.to_numeric(df[col].astype(str).str.replace(',', '.'), errors='coerce').fillna(0.0).clip(lower=0.0)
            raw_wt_sum += clean_col
            mol = clean_col / info['mw']
            comp_info_map[col] = info
            if info['type'] == 'oxide':
                mol_amounts[col], cat_amounts[col], ox_amounts[col] = mol, mol * info['cat'], mol * info['ox']
            elif info['type'] == 'halogen':
                hal_amounts[col] = mol
            elif info['type'] == 'element':
                el_amounts[col] = mol

    total_ox_raw = ox_amounts.sum(axis=1)
    grouped_rows = {}

    for idx in df.index:
        spectrum_name = str(df.loc[idx, 'Spectrum']).strip()
        if total_ox_raw[idx] == 0:
            if el_amounts.empty or el_amounts.loc[idx].sum() == 0:
                continue
            el_row = el_amounts.loc[idx]
            sulf_hit = match_sulfide_from_ima(all_models, el_row, include_exotic)
            if sulf_hit:
                mod, norm = sulf_hit
                grp, min_name = mod['group'], mod['name']
                group_name = grp if '(IMA)' in grp else f"{grp} (IMA)"
                apfu_cur = {el: val * norm for el, val in el_row.items() if val > 0}
                order_key = lambda x: (1 if x in ['S', 'Se', 'Te'] else (0.5 if x in ['As', 'Sb', 'Bi'] else 0), -ELEMENT_PHYSICS[x][0])
                els = sorted(apfu_cur.keys(), key=order_key)
                formula_str = "".join([f"{el}{apfu_cur[el]:.2f}" for el in els if apfu_cur[el] >= 0.005])
                table_elements = {el: round(apfu_cur[el], 3) for el in els}
                row_dict = {'Spectrum': spectrum_name, 'Mineral': min_name, 'Formula': formula_str, 'Total_%': round(raw_wt_sum[idx], 2), 'Sum_Atoms': round(sum(apfu_cur.values()), 3), **table_elements}
                grouped_rows.setdefault(group_name, []).append(row_dict)
            else:
                apfu_cur = {el: (val / el_row.sum()) * 100.0 for el, val in el_row.items() if val > 0}
                els = list(apfu_cur.keys())
                formula_str = "".join([f"{el}{apfu_cur[el]:.1f}%" for el in els])
                table_elements = {el: round(apfu_cur[el], 2) for el in els}
                row_dict = {'Spectrum': spectrum_name, 'Mineral': 'Unidentified Sulfide', 'Formula': formula_str, 'Total_%': round(raw_wt_sum[idx], 2), **table_elements}
                grouped_rows.setdefault("Unidentified Sulfides", []).append(row_dict)
            continue
        total_pos_charge = sum(
            cat_amounts.loc[idx, col] * ELEMENT_PHYSICS[info['element']][1]
            for col, info in comp_info_map.items() if info['type'] == 'oxide'
        )
        cat_by_el = {info['element']: cat_amounts.loc[idx, col] for col, info in comp_info_map.items() if info['type'] == 'oxide'}
        
        f_raw = hal_amounts.loc[idx, 'F'] if 'F' in hal_amounts.columns else 0.0
        cl_raw = hal_amounts.loc[idx, 'Cl'] if 'Cl' in hal_amounts.columns else 0.0
        f_wt, cl_wt = f_raw * ELEMENT_PHYSICS['F'][0], cl_raw * ELEMENT_PHYSICS['Cl'][0]
        o_eq_halogens = (f_wt * 0.42107 + cl_wt * 0.22564) if (f_wt + cl_wt) >= 0.05 else 0.0

        ima_hit = match_mineral_from_ima(all_models, pd.Series(cat_by_el), total_pos_charge, f_raw, raw_wt_sum[idx], include_exotic)

        if ima_hit:
            mod, norm = ima_hit
            grp, min_name = mod['group'], mod['name']
            group_name = grp if '(IMA)' in grp else f"{grp} (IMA)"
            extra_cols, extra_wt_sum, h2o_mol_apfu = {}, 0.0, 0.0
            
            if mod.get('exotic_alternatives'):
                extra_cols['HP_HT_Polymorphs'] = ", ".join(mod['exotic_alternatives'])

            if grp == 'Feldspar':
                ox_feld = total_ox_raw[idx] + (0.5 * cat_amounts.loc[idx, 'FeO'] if 'FeO' in cat_amounts.columns else 0.0)
                norm = 8.0 / ox_feld
                apfu_cur = {('Fe3+' if col == 'FeO' else info['element']): cat_amounts.loc[idx, col] * norm for col, info in comp_info_map.items() if info['type'] == 'oxide'}
                sum_alk = apfu_cur.get('Ca', 0) + apfu_cur.get('Na', 0) + apfu_cur.get('K', 0) + apfu_cur.get('Rb', 0)
                an = (apfu_cur.get('Ca', 0) / sum_alk * 100) if sum_alk > 0 else 0
                or_ = ((apfu_cur.get('K', 0) + apfu_cur.get('Rb', 0)) / sum_alk * 100) if sum_alk > 0 else 0
                extra_cols['An_%'], extra_cols['Or_%'] = round(an, 1), round(or_, 1)
                o_eq_halogens = 0.0
                if 'FeO' in cat_amounts.columns: extra_wt_sum += 0.5 * cat_amounts.loc[idx, 'FeO'] * 15.999

            elif grp in ['Mica', 'Chlorite']:
                raw_apfu = {el: val * norm for el, val in cat_by_el.items()}
                if grp == 'Mica' and 'Li' in mod['light_cats']:
                    li_apfu = mod['light_cats']['Li']
                    raw_apfu['Li'] = li_apfu
                    li2o_wt = ((li_apfu / 2.0) / norm) * 29.88
                    extra_wt_sum += li2o_wt
                    extra_cols['Li2O_calc%'] = round(li2o_wt, 2)

                apfu_cur = split_al_coordination(raw_apfu, 4.0)
                if grp == 'Mica':
                    inter = sum(raw_apfu.get(e, 0) for e in ['K', 'Na', 'Ca', 'Ba', 'Cs', 'Rb'])
                    extra_cols['Oct_Sum'] = round(sum(raw_apfu.values()) - inter - 4.0, 2)
                else:
                    mg, fe = raw_apfu.get('Mg', 0), raw_apfu.get('Fe', 0)
                    extra_cols['Fe#_%'] = round((fe / (fe + mg) * 100) if (fe + mg) > 0 else 0, 1)

            elif grp in ['Epidote', 'Allanite']:
                norm = 8.0 / sum(cat_by_el.values())
                apfu_cur = {el: val * norm for el, val in cat_by_el.items()}
                fe_tot = apfu_cur.pop('Fe', 0.0)
                pos_no_fe = sum(apfu_cur[el] * ELEMENT_PHYSICS[el][1] for el in apfu_cur)
                fe3 = min(fe_tot, max(0.0, 25.0 - pos_no_fe - 2.0 * fe_tot))
                if fe3 > 0: apfu_cur['Fe3+'] = fe3
                if (fe_tot - fe3) > 0: apfu_cur['Fe2+'] = fe_tot - fe3
                extra_wt_sum += 0.5 * (fe3 / norm) * 15.999

            elif grp == 'Apatite':
                norm = 8.0 / sum(cat_by_el.values())
                apfu_cur = {el: val * norm for el, val in cat_by_el.items()}
                f_ap, cl_ap = f_raw * norm, cl_raw * norm
                oh_ap = max(0.0, 1.0 - f_ap - cl_ap)
                mod = mod.copy()
                mod['oh_apfu'], mod['f_apfu'] = oh_ap, f_ap
                if 'apatite' in min_name.lower():
                    if f_ap >= cl_ap and f_ap >= oh_ap: min_name = 'Fluorapatite'
                    elif cl_ap > f_ap and cl_ap >= oh_ap: min_name = 'Chlorapatite'
                    else: min_name = 'Hydroxylapatite'

            elif grp == 'Bastnäsite':
                norm = mod['sum_heavy_cat'] / sum(cat_by_el.values())
                apfu_cur = {el: val * norm for el, val in cat_by_el.items()}
                c_cnt = mod['light_cats'].get('C', mod['sum_heavy_cat'])
                apfu_cur['C'] = c_cnt
                co2_wt = (c_cnt / norm) * 44.01
                extra_wt_sum += co2_wt
                extra_cols['CO2_calc%'] = round(co2_wt, 2)
                oh_comp = max(0.0, mod['f_apfu'] - f_raw * norm)
                if oh_comp > 0:
                    mod = mod.copy()
                    mod['oh_apfu'] = oh_comp

            else:
                apfu_cur = {el: val * norm for el, val in cat_by_el.items()}
                for l_el, l_cnt in mod['light_cats'].items():
                    apfu_cur[l_el] = l_cnt
                    if l_el == 'C':
                        norm = 1.0 / sum(cat_by_el.values())
                        apfu_cur = {el: val * norm for el, val in cat_by_el.items()}
                        apfu_cur['C'] = 1.0
                        co2_wt = (1.0 / norm) * 44.01
                        extra_wt_sum += co2_wt
                        extra_cols['CO2_calc%'] = round(co2_wt, 2)
                if grp == 'Beryl':
                    h2o_mol_apfu = 1.3642 * apfu_cur.get('Na', 0.0) + 0.4075
                    beo_wt = (apfu_cur.get('Be', 3.0) / norm) * 25.011
                    extra_wt_sum += beo_wt
                    extra_cols['BeO_calc%'] = round(beo_wt, 2)

            f_apfu = f_raw * norm if o_eq_halogens > 0 else 0.0
            cl_apfu = cl_raw * norm if o_eq_halogens > 0 else 0.0
            oh_apfu = mod['oh_apfu'] if grp == 'Apatite' else max(0.0, mod['oh_apfu'] - max(0.0, (f_apfu + cl_apfu) - mod['f_apfu']))
            h2o_wt = (((oh_apfu / 2.0) + h2o_mol_apfu) / norm) * 18.015 if ((oh_apfu / 2.0) + h2o_mol_apfu) > 0 else 0.0
            
            if h2o_wt > 0: extra_cols['H2O_wt%'] = round(h2o_wt, 2)
            if o_eq_halogens > 0: extra_cols['-O=F,Cl_wt%'] = round(-o_eq_halogens, 2)
            extra_cols['Total_%'] = round(raw_wt_sum[idx] + extra_wt_sum + h2o_wt - o_eq_halogens, 2)

            els = sorted(apfu_cur.keys(), key=get_ionic_potential)
            ox_num = 12 if grp == 'Apatite' else int(round((mod['neg_charge'] - oh_apfu - f_apfu - cl_apfu) / 2.0))
            formula_str = "".join([f"{el}{apfu_cur[el]:.2f}" for el in els if apfu_cur[el] >= 0.005]) + (f"O{ox_num}" if ox_num > 0 else "")
            if oh_apfu >= 0.005: formula_str += f"(OH){oh_apfu:.2f}"
            if f_apfu >= 0.005: formula_str += f"F{f_apfu:.2f}"
            if cl_apfu >= 0.005: formula_str += f"Cl{cl_apfu:.2f}"
            if h2o_mol_apfu >= 0.005: formula_str += f"·{h2o_mol_apfu:.2f}H2O"

            table_elements = {el: round(apfu_cur[el], 3) for el in els if apfu_cur[el] > 0}
            if f_apfu > 0: table_elements['F'] = round(f_apfu, 3)
            if cl_apfu > 0: table_elements['Cl'] = round(cl_apfu, 3)
            if oh_apfu > 0: table_elements['OH_calc'] = round(oh_apfu, 3)
            if h2o_mol_apfu > 0: table_elements['H2O_apfu'] = round(h2o_mol_apfu, 3)

        else:
            group_name, min_name, extra_cols = "Unidentified", "Unidentified", {}
            norm = 12.0 / total_ox_raw[idx]
            apfu_cur = {el: val * norm for el, val in cat_by_el.items()}
            if o_eq_halogens > 0: extra_cols['-O=F,Cl_wt%'] = round(-o_eq_halogens, 2)
            extra_cols['Total_%'] = round(raw_wt_sum[idx] - o_eq_halogens, 2)
            els = sorted(apfu_cur.keys(), key=get_ionic_potential)
            formula_str = "".join([f"{el}{apfu_cur[el]:.2f}" for el in els if apfu_cur[el] >= 0.005]) + "O12"
            table_elements = {el: round(apfu_cur[el], 3) for el in els if apfu_cur[el] > 0}

        row_dict = {'Spectrum': spectrum_name, 'Mineral': min_name, 'Formula': formula_str, **extra_cols, 'Sum_Cat': round(sum(apfu_cur.values()), 3), **table_elements}
        grouped_rows.setdefault(group_name, []).append(row_dict)

    output_buffer = BytesIO()
    with pd.ExcelWriter(output_buffer, engine='openpyxl') as writer:
        for g_name, rows in grouped_rows.items():
            pd.DataFrame(rows).fillna(0.0).to_excel(writer, sheet_name=g_name[:31], index=False)

    st.success(f"Готово! Обработано анализов: {sum(len(r) for r in grouped_rows.values())}, выделено групп: {len(grouped_rows)}")
    st.download_button(
        label="📥 Скачать итоговый Excel-отчёт (.xlsx)",
        data=output_buffer.getvalue(),
        file_name="minerals_IMA_calculated.xlsx",
        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        type="primary"
    )

    tabs = st.tabs(list(grouped_rows.keys()))
    for tab, (g_name, rows) in zip(tabs, grouped_rows.items()):
        with tab:
            g_df = pd.DataFrame(rows).fillna(0.0)
            col_config = {}
            if 'HP_HT_Polymorphs' in g_df.columns:
                g_df['HP_HT_Polymorphs'] = g_df['HP_HT_Polymorphs'].replace(0.0, "")
                unique_alts = sorted({alt.strip() for val in g_df['HP_HT_Polymorphs'] if val for alt in str(val).split(',')})
                if unique_alts:
                    col_config['HP_HT_Polymorphs'] = st.column_config.SelectboxColumn(
                        "Полиморфы ВД / ВТ (альтернативы)",
                        options=[""] + unique_alts,
                        help="Доступные высокобарические или высокотемпературные полиморфы из базы IMA"
                    )
            st.data_editor(g_df, column_config=col_config, use_container_width=True, hide_index=True)
