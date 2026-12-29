"""Identifier-quadgram parity for log_triage.py (Issue #4251, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifier-quadgrams = all overlapping length-4 substrings of each
identifier, as-is case; identifiers shorter than 4 contribute none.
Code-only divergence pinned: no identifier-quadgram anchors in repo
Markdown.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "log_triage.py"


def _identifiers():
    tree = ast.parse(TARGET.read_text(encoding="utf-8"))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
    return out


def _quadgrams(identifier):
    return [identifier[i:i + 4] for i in range(len(identifier) - 3)]


class TestLogTriageIdentQuadgram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [g for s in cls.ids for g in _quadgrams(s)]
        cls.dist = [g for s in cls.distinct for g in _quadgrams(s)]

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)
        self.assertEqual(len(self.occ), 4469)
        self.assertEqual(len(self.dist), 1050)
        self.assertEqual(len(set(self.occ)), 693)
        self.assertEqual(len(set(self.dist)), 693)

    def test_full_quadgram_distributions(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.occ).items())), {'ACTO': 3, 'AIL_': 3, 'ALE_': 3, 'AP_F': 3, 'ARN_': 3, 'ATIO': 3, 'ATUR': 3, 'AULT': 18, 'AX_S': 3, 'Argu': 1, 'BURS': 3, 'CLOS': 6, 'COLU': 7, 'CTOR': 3, 'DEFA': 18, 'D_CO': 2, 'Data': 16, 'Deco': 3, 'Dict': 1, 'Dire': 1, 'ED_C': 2, 'EFAU': 18, 'EN_C': 2, 'EQUI': 2, 'E_CA': 3, 'E_CO': 3, 'E_FA': 3, 'E_GA': 3, 'E_WA': 3, 'Erro': 25, 'Exce': 1, 'FACT': 3, 'FAIL': 3, 'FAUL': 18, 'FROZ': 2, 'GAP_': 3, 'IL_M': 3, 'ION_': 3, 'IRED': 2, 'JSON': 1, 'LE_G': 3, 'LOSU': 6, 'LT_B': 3, 'LT_C': 6, 'LT_M': 3, 'LT_S': 3, 'LT_T': 3, 'LUMN': 7, 'L_MM': 3, 'MAX_': 3, 'NDec': 1, 'N_CO': 2, 'N_MM': 3, 'N_PC': 3, 'OLUM': 7, 'ONDe': 1, 'ON_P': 3, 'ORQU': 6, 'OSEr': 2, 'OSUR': 6, 'OZEN': 2, 'Opti': 9, 'P_FA': 3, 'Pars': 1, 'Path': 9, 'QUE_': 6, 'QUIR': 2, 'RATI': 3, 'RED_': 2, 'REQU': 2, 'RE_F': 3, 'RE_W': 3, 'RN_M': 3, 'ROWS': 3, 'ROZE': 2, 'RQUE': 6, 'RST_': 3, 'Read': 1, 'SATU': 3, 'SErr': 2, 'SOND': 1, 'STAL': 3, 'ST_R': 3, 'SURE': 6, 'Seed': 9, 'Sequ': 6, 'TALE': 3, 'TION': 3, 'TORQ': 6, 'TURA': 3, 'T_BU': 3, 'T_CL': 6, 'T_MA': 3, 'T_RO': 3, 'T_ST': 3, 'T_TO': 3, 'Temp': 1, 'Thre': 7, 'Tria': 9, 'Type': 1, 'UE_C': 6, 'UIRE': 2, 'ULT_': 18, 'UMNS': 7, 'URAT': 3, 'URE_': 6, 'URST': 3, 'Unic': 2, 'Valu': 2, 'WARN': 3, 'X_SA': 3, 'ZEN_': 2, '_BUR': 3, '_CAP': 3, '_CLO': 6, '_COL': 7, '_FAC': 3, '_FAI': 3, '_GAP': 3, '_MAX': 3, '_PCT': 3, '_ROW': 3, '_SAT': 3, '_STA': 3, '_TOR': 3, '_WAR': 3, '__do': 1, '__fi': 1, '__na': 1, '_arg': 11, '_box': 4, '_bre': 9, '_bur': 5, '_cap': 6, '_con': 2, '_cou': 2, '_dir': 9, '_doc': 1, '_epi': 4, '_eve': 3, '_fac': 7, '_fai': 7, '_fil': 1, '_fin': 4, '_fix': 5, '_fro': 5, '_gap': 11, '_jso': 2, '_lim': 2, '_log': 2, '_max': 8, '_nam': 1, '_non': 4, '_num': 7, '_onl': 4, '_out': 4, '_par': 4, '_pct': 10, '_pic': 7, '_res': 2, '_row': 33, '_run': 12, '_sat': 6, '_scr': 3, '_see': 5, '_tes': 3, '_tex': 5, '_war': 11, '_wri': 5, 'aErr': 16, 'ach_': 9, 'acla': 2, 'acti': 2, 'acto': 7, 'ad_t': 1, 'add_': 10, 'ader': 4, 'age_': 7, 'ail_': 7, 'aile': 3, 'al_o': 4, 'ale_': 24, 'alid': 2, 'alie': 22, 'alue': 10, 'ame_': 1, 'ames': 4, 'ance': 5, 'andl': 2, 'ange': 5, 'anom': 22, 'ap_f': 6, 'ap_l': 2, 'appe': 15, 'aren': 2, 'argp': 1, 'args': 16, 'argu': 10, 'argv': 2, 'arn_': 15, 'arse': 21, 'aryD': 1, 'asdi': 1, 'asin': 4, 'assi': 2, 'ataE': 16, 'atac': 2, 'ated': 14, 'atio': 24, 'atis': 1, 'atur': 33, 'ault': 9, 'ax_m': 3, 'ax_r': 5, 'ax_s': 6, 'aylo': 3, 'besi': 3, 'bjec': 1, 'bool': 5, 'brea': 17, 'burs': 17, 'cept': 1, 'ch_e': 4, 'ch_r': 5, 'chec': 20, 'clas': 4, 'clea': 3, 'clos': 44, 'code': 5, 'codi': 4, 'colu': 3, 'come': 9, 'cont': 2, 'coun': 2, 'crea': 4, 'crip': 4, 'ctRe': 1, 'ctio': 2, 'ctor': 22, 'cube': 7, 'curr': 7, 'dTri': 9, 'd_ar': 10, 'd_co': 2, 'd_pi': 7, 'd_ro': 5, 'd_te': 1, 'data': 2, 'date': 2, 'dd_a': 10, 'deDe': 2, 'deEr': 3, 'de_b': 4, 'de_s': 3, 'defa': 9, 'delt': 4, 'dent': 1, 'der_': 2, 'derr': 1, 'desc': 1, 'deta': 4, 'dian': 1, 'dict': 7, 'ding': 4, 'dire': 14, 'dnam': 4, 'doc_': 1, 'dump': 2, 'eDec': 2, 'eErr': 6, 'e_ar': 1, 'e_bo': 4, 'e_br': 9, 'e_ca': 6, 'e_co': 2, 'e_fa': 7, 'e_fi': 9, 'e_fr': 5, 'e_ga': 11, 'e_ma': 3, 'e_no': 4, 'e_re': 2, 'e_ro': 4, 'e_sc': 3, 'e_se': 5, 'e_te': 2, 'e_wa': 11, 'each': 17, 'ead_': 1, 'eade': 4, 'easi': 4, 'ecks': 6, 'ecod': 3, 'ecto': 15, 'edTr': 9, 'ed_c': 2, 'ed_p': 7, 'ed_r': 5, 'edia': 1, 'eedT': 9, 'eeds': 6, 'efau': 9, 'eldn': 4, 'elf_': 3, 'elta': 4, 'empf': 1, 'empo': 1, 'en_r': 8, 'ence': 6, 'enco': 4, 'ende': 2, 'engt': 4, 'entP': 1, 'entr': 7, 'ents': 6, 'enum': 2, 'epis': 4, 'epti': 1, 'eque': 6, 'er_t': 2, 'erat': 2, 'erdi': 2, 'erif': 9, 'erty': 1, 'escr': 1, 'esho': 31, 'esid': 3, 'esol': 1, 'esul': 28, 'etai': 4, 'even': 6, 'evio': 4, 'ewli': 1, 'exis': 2, 'exit': 1, 'f_te': 3, 'fact': 7, 'fail': 10, 'faul': 9, 'fied': 9, 'fiel': 5, 'file': 3, 'fina': 7, 'fini': 6, 'fixt': 5, 'flag': 4, 'floa': 20, 'froz': 16, 'g_ev': 3, 'gap_': 8, 'gaps': 5, 'ge_c': 2, 'ge_r': 2, 'ge_s': 3, 'gpar': 1, 'gths': 4, 'gume': 11, 'h_ep': 4, 'h_ro': 5, 'hand': 2, 'heck': 20, 'help': 4, 'hold': 31, 'hres': 31, 'iage': 47, 'icod': 2, 'ictR': 1, 'idat': 2, 'ide_': 7, 'ield': 5, 'ifie': 9, 'il_m': 7, 'ile_': 1, 'iled': 3, 'imes': 10, 'imit': 2, 'inal': 7, 'incr': 4, 'inde': 3, 'ines': 9, 'ing_': 7, 'init': 6, 'inst': 5, 'ion_': 24, 'iona': 9, 'ious': 4, 'ipti': 1, 'irec': 15, 'is_d': 1, 'isfi': 2, 'isin': 5, 'isod': 4, 'isol': 5, 'isse': 14, 'issi': 6, 'isti': 1, 'ists': 2, 'ite_': 7, 'itiv': 3, 'itli': 1, 'ixtu': 5, 'ject': 1, 'join': 6, 'json': 7, 'kwar': 2, 'l_lo': 2, 'l_mm': 7, 'l_ou': 4, 'lags': 2, 'lass': 4, 'late': 5, 'ldna': 4, 'le__': 1, 'le_f': 5, 'le_g': 11, 'le_n': 4, 'le_r': 4, 'lean': 3, 'leng': 4, 'lf_t': 3, 'lida': 2, 'lies': 22, 'limi': 2, 'line': 10, 'list': 12, 'litl': 1, 'load': 4, 'loat': 20, 'losu': 44, 'lt_f': 1, 'lt_j': 2, 'ltas': 4, 'lts_': 8, 'lueE': 2, 'lues': 1, 'lumn': 3, 'main': 7, 'mali': 22, 'math': 2, 'max_': 14, 'mber': 7, 'me__': 1, 'medi': 1, 'ment': 11, 'mera': 2, 'miss': 20, 'mpfi': 1, 'mpor': 1, 'n_bu': 5, 'n_ma': 5, 'n_mm': 7, 'n_on': 4, 'n_pc': 10, 'n_ro': 12, 'n_ru': 4, 'nal_': 4, 'name': 11, 'narg': 1, 'ncod': 4, 'ncre': 4, 'nden': 1, 'nder': 2, 'ndex': 2, 'ndle': 2, 'newl': 1, 'ng_e': 3, 'ng_t': 4, 'ngth': 4, 'nico': 2, 'ninc': 4, 'nite': 6, 'noma': 22, 'noni': 4, 'nsor': 3, 'nsta': 5, 'ntPa': 1, 'ntro': 2, 'ntry': 7, 'numb': 7, 'nume': 2, 'oads': 1, 'obje': 1, 'oc__': 1, 'odeD': 2, 'odeE': 3, 'odes': 4, 'odin': 4, 'ol_l': 2, 'olat': 5, 'olds': 31, 'olum': 3, 'olve': 1, 'omal': 22, 'on_b': 5, 'on_m': 5, 'on_p': 10, 'on_r': 4, 'onal': 9, 'onin': 4, 'only': 4, 'ontr': 2, 'open': 1, 'oper': 1, 'orar': 1, 'orqu': 6, 'orte': 5, 'osit': 3, 'osur': 44, 'ount': 2, 'outc': 9, 'outs': 4, 'ow_n': 7, 'ozen': 16, 'p_fa': 6, 'p_li': 2, 'pare': 2, 'pars': 20, 'part': 3, 'path': 19, 'payl': 3, 'peEr': 1, 'pend': 15, 'pert': 1, 'pfil': 1, 'pick': 7, 'piso': 4, 'plit': 2, 'pora': 1, 'pose': 5, 'posi': 3, 'ppen': 15, 'prev': 4, 'prin': 5, 'prop': 1, 'ptio': 11, 'que_': 6, 'quen': 6, 'r_te': 2, 'rang': 5, 'rary': 1, 'rate': 11, 'rati': 24, 'rdic': 2, 're_b': 9, 're_f': 7, 're_m': 3, 're_w': 11, 'reac': 17, 'read': 4, 'reas': 4, 'rect': 15, 'rend': 2, 'rent': 9, 'resh': 31, 'reso': 1, 'resu': 28, 'revi': 4, 'rgpa': 1, 'rgum': 11, 'riag': 47, 'rifi': 9, 'rint': 5, 'ript': 4, 'rite': 7, 'rn_m': 7, 'rn_o': 4, 'rn_r': 4, 'rol_': 2, 'rope': 1, 'row_': 7, 'rows': 42, 'roze': 16, 'rque': 6, 'rren': 7, 'rror': 25, 'rse_': 7, 'rser': 13, 'rst_': 7, 'rsts': 5, 'rted': 5, 'runs': 7, 'ryDi': 1, 's_di': 9, 'satu': 33, 'scri': 4, 'sdic': 1, 'se_a': 1, 'se_f': 4, 'se_s': 2, 'sed_': 7, 'seed': 23, 'self': 17, 'sfin': 2, 'shol': 31, 'side': 7, 'sify': 2, 'sing': 10, 'sins': 5, 'siti': 3, 'sode': 4, 'sola': 5, 'solv': 1, 'sort': 5, 'spli': 2, 'ssed': 14, 'ssif': 2, 'ssin': 6, 'st_r': 7, 'stal': 28, 'stan': 5, 'stat': 1, 'stde': 1, 'stic': 1, 'stri': 2, 'sult': 28, 'sure': 44, 'tPar': 1, 'tRea': 1, 't_fa': 1, 't_js': 2, 't_ro': 7, 'taEr': 16, 'tacl': 2, 'tail': 4, 'tale': 28, 'tanc': 5, 'tati': 1, 'taus': 7, 'tcom': 9, 'tder': 1, 'te_f': 5, 'te_t': 2, 'ted_': 7, 'temp': 1, 'test': 3, 'text': 5, 'thre': 24, 'tics': 1, 'time': 10, 'tion': 37, 'tist': 1, 'tive': 3, 'tlin': 1, 'torq': 6, 'tory': 16, 'tria': 38, 'trip': 2, 'trol': 2, 'ts_d': 8, 'tsid': 4, 'tupl': 4, 'tura': 33, 'ture': 5, 'type': 6, 'ubes': 7, 'ueEr': 2, 'ue_c': 6, 'uenc': 6, 'ult_': 3, 'ults': 15, 'umbe': 7, 'umen': 11, 'umer': 2, 'umps': 2, 'unso': 3, 'uple': 4, 'urat': 33, 'ure_': 30, 'urre': 7, 'urst': 17, 'utco': 9, 'utsi': 4, 'vali': 2, 'valu': 8, 'vent': 6, 'verd': 2, 'veri': 9, 'viou': 4, 'w_nu': 7, 'warg': 2, 'warn': 15, 'wlin': 1, 'writ': 7, 'x_mm': 3, 'x_ru': 5, 'x_sa': 6, 'xcep': 1, 'xist': 2, 'xtur': 5, 'yDir': 1, 'yloa': 3, 'ypeE': 1, 'zen_': 8}
        )
        self.assertEqual(
            dict(sorted(collections.Counter(self.dist).items())), {'ACTO': 1, 'AIL_': 1, 'ALE_': 1, 'AP_F': 1, 'ARN_': 1, 'ATIO': 1, 'ATUR': 1, 'AULT': 6, 'AX_S': 1, 'Argu': 1, 'BURS': 1, 'CLOS': 2, 'COLU': 3, 'CTOR': 1, 'DEFA': 6, 'D_CO': 1, 'Data': 1, 'Deco': 2, 'Dict': 1, 'Dire': 1, 'ED_C': 1, 'EFAU': 6, 'EN_C': 1, 'EQUI': 1, 'E_CA': 1, 'E_CO': 1, 'E_FA': 1, 'E_GA': 1, 'E_WA': 1, 'Erro': 7, 'Exce': 1, 'FACT': 1, 'FAIL': 1, 'FAUL': 6, 'FROZ': 1, 'GAP_': 1, 'IL_M': 1, 'ION_': 1, 'IRED': 1, 'JSON': 1, 'LE_G': 1, 'LOSU': 2, 'LT_B': 1, 'LT_C': 2, 'LT_M': 1, 'LT_S': 1, 'LT_T': 1, 'LUMN': 3, 'L_MM': 1, 'MAX_': 1, 'NDec': 1, 'N_CO': 1, 'N_MM': 1, 'N_PC': 1, 'OLUM': 3, 'ONDe': 1, 'ON_P': 1, 'ORQU': 2, 'OSEr': 1, 'OSUR': 2, 'OZEN': 1, 'Opti': 1, 'P_FA': 1, 'Pars': 1, 'Path': 1, 'QUE_': 2, 'QUIR': 1, 'RATI': 1, 'RED_': 1, 'REQU': 1, 'RE_F': 1, 'RE_W': 1, 'RN_M': 1, 'ROWS': 1, 'ROZE': 1, 'RQUE': 2, 'RST_': 1, 'Read': 1, 'SATU': 1, 'SErr': 1, 'SOND': 1, 'STAL': 1, 'ST_R': 1, 'SURE': 2, 'Seed': 1, 'Sequ': 1, 'TALE': 1, 'TION': 1, 'TORQ': 2, 'TURA': 1, 'T_BU': 1, 'T_CL': 2, 'T_MA': 1, 'T_RO': 1, 'T_ST': 1, 'T_TO': 1, 'Temp': 1, 'Thre': 1, 'Tria': 1, 'Type': 1, 'UE_C': 2, 'UIRE': 1, 'ULT_': 6, 'UMNS': 3, 'URAT': 1, 'URE_': 2, 'URST': 1, 'Unic': 1, 'Valu': 1, 'WARN': 1, 'X_SA': 1, 'ZEN_': 1, '_BUR': 1, '_CAP': 1, '_CLO': 2, '_COL': 3, '_FAC': 1, '_FAI': 1, '_GAP': 1, '_MAX': 1, '_PCT': 1, '_ROW': 1, '_SAT': 1, '_STA': 1, '_TOR': 1, '_WAR': 1, '__do': 1, '__fi': 1, '__na': 1, '_arg': 2, '_box': 1, '_bre': 2, '_bur': 1, '_cap': 1, '_con': 1, '_cou': 1, '_dir': 2, '_doc': 1, '_epi': 1, '_eve': 1, '_fac': 2, '_fai': 1, '_fil': 1, '_fin': 1, '_fix': 1, '_fro': 1, '_gap': 2, '_jso': 1, '_lim': 1, '_log': 1, '_max': 2, '_nam': 1, '_non': 1, '_num': 1, '_onl': 1, '_out': 1, '_par': 1, '_pct': 2, '_pic': 1, '_res': 1, '_row': 7, '_run': 3, '_sat': 1, '_scr': 1, '_see': 2, '_tes': 1, '_tex': 3, '_war': 2, '_wri': 1, 'aErr': 1, 'ach_': 2, 'acla': 1, 'acti': 1, 'acto': 2, 'ad_t': 1, 'add_': 1, 'ader': 2, 'age_': 3, 'ail_': 1, 'aile': 1, 'al_o': 1, 'ale_': 5, 'alid': 1, 'alie': 1, 'alue': 3, 'ame_': 1, 'ames': 1, 'ance': 1, 'andl': 1, 'ange': 1, 'anom': 1, 'ap_f': 1, 'ap_l': 1, 'appe': 1, 'aren': 1, 'argp': 1, 'args': 4, 'argu': 1, 'argv': 1, 'arn_': 3, 'arse': 6, 'aryD': 1, 'asdi': 1, 'asin': 1, 'assi': 1, 'ataE': 1, 'atac': 1, 'ated': 3, 'atio': 5, 'atis': 1, 'atur': 7, 'ault': 2, 'ax_m': 1, 'ax_r': 1, 'ax_s': 1, 'aylo': 1, 'besi': 1, 'bjec': 1, 'bool': 1, 'brea': 3, 'burs': 3, 'cept': 1, 'ch_e': 1, 'ch_r': 1, 'chec': 2, 'clas': 2, 'clea': 1, 'clos': 7, 'code': 3, 'codi': 1, 'colu': 1, 'come': 1, 'cont': 1, 'coun': 1, 'crea': 1, 'crip': 2, 'ctRe': 1, 'ctio': 1, 'ctor': 4, 'cube': 1, 'curr': 1, 'dTri': 1, 'd_ar': 1, 'd_co': 1, 'd_pi': 1, 'd_ro': 1, 'd_te': 1, 'data': 1, 'date': 1, 'dd_a': 1, 'deDe': 1, 'deEr': 2, 'de_b': 1, 'de_s': 1, 'defa': 2, 'delt': 1, 'dent': 1, 'der_': 1, 'derr': 1, 'desc': 1, 'deta': 1, 'dian': 1, 'dict': 3, 'ding': 1, 'dire': 1, 'dnam': 1, 'doc_': 1, 'dump': 1, 'eDec': 1, 'eErr': 4, 'e_ar': 1, 'e_bo': 1, 'e_br': 2, 'e_ca': 1, 'e_co': 1, 'e_fa': 1, 'e_fi': 2, 'e_fr': 1, 'e_ga': 2, 'e_ma': 1, 'e_no': 1, 'e_re': 1, 'e_ro': 1, 'e_sc': 1, 'e_se': 2, 'e_te': 1, 'e_wa': 2, 'each': 3, 'ead_': 1, 'eade': 2, 'easi': 1, 'ecks': 1, 'ecod': 2, 'ecto': 2, 'edTr': 1, 'ed_c': 1, 'ed_p': 1, 'ed_r': 1, 'edia': 1, 'eedT': 1, 'eeds': 2, 'efau': 2, 'eldn': 1, 'elf_': 1, 'elta': 1, 'empf': 1, 'empo': 1, 'en_r': 2, 'ence': 1, 'enco': 1, 'ende': 1, 'engt': 1, 'entP': 1, 'entr': 1, 'ents': 2, 'enum': 1, 'epis': 1, 'epti': 1, 'eque': 1, 'er_t': 1, 'erat': 1, 'erdi': 1, 'erif': 1, 'erty': 1, 'escr': 1, 'esho': 2, 'esid': 1, 'esol': 1, 'esul': 4, 'etai': 1, 'even': 2, 'evio': 1, 'ewli': 1, 'exis': 1, 'exit': 1, 'f_te': 1, 'fact': 2, 'fail': 2, 'faul': 2, 'fied': 1, 'fiel': 2, 'file': 3, 'fina': 2, 'fini': 2, 'fixt': 1, 'flag': 2, 'floa': 1, 'froz': 3, 'g_ev': 1, 'gap_': 2, 'gaps': 1, 'ge_c': 1, 'ge_r': 1, 'ge_s': 1, 'gpar': 1, 'gths': 1, 'gume': 2, 'h_ep': 1, 'h_ro': 1, 'hand': 1, 'heck': 2, 'help': 1, 'hold': 2, 'hres': 2, 'iage': 5, 'icod': 1, 'ictR': 1, 'idat': 1, 'ide_': 2, 'ield': 2, 'ifie': 1, 'il_m': 1, 'ile_': 1, 'iled': 1, 'imes': 1, 'imit': 1, 'inal': 2, 'incr': 1, 'inde': 2, 'ines': 2, 'ing_': 2, 'init': 2, 'inst': 1, 'ion_': 5, 'iona': 1, 'ious': 1, 'ipti': 1, 'irec': 2, 'is_d': 1, 'isfi': 1, 'isin': 1, 'isod': 1, 'isol': 1, 'isse': 2, 'issi': 2, 'isti': 1, 'ists': 1, 'ite_': 2, 'itiv': 1, 'itli': 1, 'ixtu': 1, 'ject': 1, 'join': 1, 'json': 2, 'kwar': 1, 'l_lo': 1, 'l_mm': 1, 'l_ou': 1, 'lags': 1, 'lass': 2, 'late': 1, 'ldna': 1, 'le__': 1, 'le_f': 1, 'le_g': 2, 'le_n': 1, 'le_r': 1, 'lean': 1, 'leng': 1, 'lf_t': 1, 'lida': 1, 'lies': 1, 'limi': 1, 'line': 3, 'list': 1, 'litl': 1, 'load': 2, 'loat': 1, 'losu': 7, 'lt_f': 1, 'lt_j': 1, 'ltas': 1, 'lts_': 1, 'lueE': 1, 'lues': 1, 'lumn': 1, 'main': 1, 'mali': 1, 'math': 1, 'max_': 3, 'mber': 1, 'me__': 1, 'medi': 1, 'ment': 2, 'mera': 1, 'miss': 4, 'mpfi': 1, 'mpor': 1, 'n_bu': 1, 'n_ma': 1, 'n_mm': 1, 'n_on': 1, 'n_pc': 2, 'n_ro': 3, 'n_ru': 1, 'nal_': 1, 'name': 3, 'narg': 1, 'ncod': 1, 'ncre': 1, 'nden': 1, 'nder': 1, 'ndex': 1, 'ndle': 1, 'newl': 1, 'ng_e': 1, 'ng_t': 1, 'ngth': 1, 'nico': 1, 'ninc': 1, 'nite': 2, 'noma': 1, 'noni': 1, 'nsor': 1, 'nsta': 1, 'ntPa': 1, 'ntro': 1, 'ntry': 1, 'numb': 1, 'nume': 1, 'oads': 1, 'obje': 1, 'oc__': 1, 'odeD': 1, 'odeE': 2, 'odes': 1, 'odin': 1, 'ol_l': 1, 'olat': 1, 'olds': 2, 'olum': 1, 'olve': 1, 'omal': 1, 'on_b': 1, 'on_m': 1, 'on_p': 2, 'on_r': 1, 'onal': 1, 'onin': 1, 'only': 1, 'ontr': 1, 'open': 1, 'oper': 1, 'orar': 1, 'orqu': 1, 'orte': 2, 'osit': 1, 'osur': 7, 'ount': 1, 'outc': 1, 'outs': 1, 'ow_n': 1, 'ozen': 3, 'p_fa': 1, 'p_li': 1, 'pare': 1, 'pars': 5, 'part': 1, 'path': 1, 'payl': 1, 'peEr': 1, 'pend': 1, 'pert': 1, 'pfil': 1, 'pick': 1, 'piso': 1, 'plit': 2, 'pora': 1, 'pose': 1, 'posi': 1, 'ppen': 1, 'prev': 1, 'prin': 1, 'prop': 1, 'ptio': 3, 'que_': 1, 'quen': 1, 'r_te': 1, 'rang': 1, 'rary': 1, 'rate': 3, 'rati': 5, 'rdic': 1, 're_b': 2, 're_f': 1, 're_m': 1, 're_w': 2, 'reac': 3, 'read': 2, 'reas': 1, 'rect': 2, 'rend': 1, 'rent': 2, 'resh': 2, 'reso': 1, 'resu': 4, 'revi': 1, 'rgpa': 1, 'rgum': 2, 'riag': 5, 'rifi': 1, 'rint': 1, 'ript': 2, 'rite': 2, 'rn_m': 1, 'rn_o': 1, 'rn_r': 1, 'rol_': 1, 'rope': 1, 'row_': 1, 'rows': 8, 'roze': 3, 'rque': 1, 'rren': 1, 'rror': 7, 'rse_': 3, 'rser': 2, 'rst_': 1, 'rsts': 1, 'rted': 2, 'runs': 2, 'ryDi': 1, 's_di': 2, 'satu': 7, 'scri': 2, 'sdic': 1, 'se_a': 1, 'se_f': 1, 'se_s': 1, 'sed_': 1, 'seed': 4, 'self': 2, 'sfin': 1, 'shol': 2, 'side': 2, 'sify': 1, 'sing': 3, 'sins': 1, 'siti': 1, 'sode': 1, 'sola': 1, 'solv': 1, 'sort': 2, 'spli': 2, 'ssed': 2, 'ssif': 1, 'ssin': 2, 'st_r': 1, 'stal': 6, 'stan': 1, 'stat': 1, 'stde': 1, 'stic': 1, 'stri': 1, 'sult': 4, 'sure': 7, 'tPar': 1, 'tRea': 1, 't_fa': 1, 't_js': 1, 't_ro': 1, 'taEr': 1, 'tacl': 1, 'tail': 1, 'tale': 6, 'tanc': 1, 'tati': 1, 'taus': 1, 'tcom': 1, 'tder': 1, 'te_f': 1, 'te_t': 1, 'ted_': 2, 'temp': 1, 'test': 1, 'text': 3, 'thre': 1, 'tics': 1, 'time': 1, 'tion': 9, 'tist': 1, 'tive': 1, 'tlin': 1, 'torq': 1, 'tory': 3, 'tria': 4, 'trip': 1, 'trol': 1, 'ts_d': 1, 'tsid': 1, 'tupl': 1, 'tura': 7, 'ture': 1, 'type': 1, 'ubes': 1, 'ueEr': 1, 'ue_c': 1, 'uenc': 1, 'ult_': 2, 'ults': 2, 'umbe': 1, 'umen': 2, 'umer': 1, 'umps': 1, 'unso': 1, 'uple': 1, 'urat': 7, 'ure_': 6, 'urre': 1, 'urst': 3, 'utco': 1, 'utsi': 1, 'vali': 1, 'valu': 2, 'vent': 2, 'verd': 1, 'veri': 1, 'viou': 1, 'w_nu': 1, 'warg': 1, 'warn': 3, 'wlin': 1, 'writ': 2, 'x_mm': 1, 'x_ru': 1, 'x_sa': 1, 'xcep': 1, 'xist': 1, 'xtur': 1, 'yDir': 1, 'yloa': 1, 'ypeE': 1, 'zen_': 2}
        )

    def test_max_and_top_quadgrams(self):
        occ = collections.Counter(self.occ)
        dist = collections.Counter(self.dist)
        self.assertEqual(max(occ.values()), 47)
        self.assertEqual(
            sorted(k for k, v in occ.items() if v == max(occ.values())),
            ['iage', 'riag'],
        )
        self.assertEqual(max(dist.values()), 9)
        self.assertEqual(
            sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('iage', 47), ('riag', 47), ('clos', 44), ('losu', 44), ('osur', 44), ('sure', 44), ('rows', 42), ('tria', 38), ('tion', 37), ('_row', 33)],
        )
        self.assertEqual(
            sorted(dist.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('tion', 9), ('rows', 8), ('Erro', 7), ('_row', 7), ('atur', 7), ('clos', 7), ('losu', 7), ('osur', 7), ('rror', 7), ('satu', 7)],
        )

    def test_no_quadgram_per_identifier_absent_and_longest(self):
        self.assertEqual(sum(len(s) < 4 for s in self.ids), 210)
        self.assertEqual(
            sum(len(s) < 4 for s in self.distinct), 30
        )
        self.assertEqual(
            sorted({s for s in self.ids if len(s) < 4}), ['a', 'abs', 'all', 'any', 'b', 'bad', 'c', 'cl', 'csv', 'd', 'exc', 'get', 'i', 'int', 'key', 'len', 'map', 'max', 'ok', 'r', 'raw', 'row', 'str', 'sum', 'sys', 't', 'tau', 'tmp', 'v', 'zip']
        )
        per = collections.Counter(len(_quadgrams(s)) for s in self.ids)
        self.assertEqual(dict(sorted(per.items())), {0: 210, 1: 156, 2: 122, 3: 135, 4: 62, 5: 54, 6: 72, 7: 86, 8: 26, 9: 12, 10: 7, 11: 26, 12: 20, 13: 8, 14: 18, 15: 24, 16: 5, 18: 4, 20: 10, 21: 3, 23: 3})
        self.assertEqual(
            dict(sorted(collections.Counter(
                len(_quadgrams(s)) for s in self.distinct).items())),
            {0: 30, 1: 24, 2: 25, 3: 26, 4: 13, 5: 16, 6: 12, 7: 16, 8: 7, 9: 2, 10: 2, 11: 8, 12: 5, 13: 2, 14: 4, 15: 8, 16: 1, 18: 1, 20: 3, 21: 1, 23: 1},
        )
        self.assertEqual(
            [i for i in range(max(per) + 1) if i not in per], [17, 19, 22]
        )
        self.assertEqual(
            sorted(self.distinct, key=lambda s: (-len(s), s))[:5],
            ['DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'closure_breach_episodes'],
        )

    def test_no_documented_identifier_quadgram_anchors(self):
        hits = []
        for path in ROOT.rglob("*.md"):
            if ".git" in path.parts:
                continue
            if "identifier-quadgram" in path.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
