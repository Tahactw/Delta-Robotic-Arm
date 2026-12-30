"""Static parity contract (#4243): scripts/analyze_results.py identifier-quadgram
distribution/4-grams vs documented identifier-quadgram anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifier-quadgrams are all overlapping length-4 substrings of each
identifier, as-is case, identifiers shorter than 4 characters contribute
none): total/distinct identifiers, total/distinct quadgrams, maximum
quadgram frequency, identifiers with no quadgram, the full
quadgram->count distribution, first/last identifiers, a SHA-256 digest
of the ordered identifier stream, and documented ``identifier-quadgram``
anchors in repo Markdown docs (exact empty set; no occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_TOTAL_QUADGRAMS = 3312
EXPECTED_DISTINCT_QUADGRAMS = 558
EXPECTED_MAX_QUADGRAM_FREQ = 130
EXPECTED_NO_QUADGRAM = 185
EXPECTED_QUADGRAM_COUNTS = {'AL_F': 2, 'AL_K': 2, 'Argu': 2, 'CASE': 2, 'COLO': 9, 'CTED': 9, 'D_CO': 9, 'D_FI': 3, 'D_RE': 2, 'Deco': 1, 'ECAS': 2, 'ECTE': 9, 'ED_C': 9, 'ED_F': 3, 'ED_R': 2, 'EED_': 2, 'ELDS': 7, 'ENT_': 2, 'EQUI': 3, 'EVEN': 2, 'EXPE': 9, 'EY_R': 2, 'Erro': 5, 'Exit': 1, 'FIEL': 7, 'FINA': 4, 'File': 7, 'GNOR': 2, 'IELD': 7, 'IGNO': 2, 'INAL': 4, 'IRED': 3, 'Iter': 1, 'JSON': 1, 'KEY_': 2, 'LORS': 9, 'L_FI': 2, 'L_KE': 2, 'NAL_': 4, 'NDec': 1, 'NORE': 2, 'NT_F': 2, 'OLOR': 9, 'ONDe': 1, 'OREC': 2, 'OSEr': 3, 'Opti': 15, 'PECT': 9, 'Pars': 2, 'Path': 17, 'QUIR': 3, 'RECA': 2, 'RED_': 3, 'REQU': 3, 'Repo': 7, 'SEED': 2, 'SErr': 3, 'SOND': 1, 'Sequ': 4, 'Syst': 1, 'TED_': 9, 'T_FI': 2, 'UIRE': 3, 'VENT': 2, 'Valu': 1, 'XPEC': 9, 'Y_RE': 2, '_COL': 9, '_FIE': 7, '_KEY': 2, '__fi': 1, '__na': 7, '_arg': 4, '_box': 6, '_byt': 1, '_col': 14, '_cor': 2, '_cou': 3, '_cub': 3, '_dir': 4, '_dup': 2, '_ent': 5, '_fac': 3, '_fil': 9, '_fin': 3, '_in_': 2, '_ind': 12, '_inp': 2, '_int': 11, '_mod': 1, '_nam': 7, '_num': 6, '_par': 2, '_per': 3, '_see': 10, '_tex': 3, '_tim': 2, '_war': 1, 'a256': 1, 'abel': 18, 'able': 1, 'abso': 1, 'acla': 1, 'acti': 2, 'acto': 3, 'ad_b': 1, 'ad_t': 1, 'add_': 3, 'ader': 5, 'aggr': 3, 'al_c': 3, 'al_e': 5, 'al_i': 2, 'alid': 6, 'alue': 32, 'alyz': 2, 'ame_': 14, 'ames': 2, 'anal': 2, 'ance': 14, 'andi': 2, 'andu': 1, 'ange': 1, 'appe': 11, 'arch': 1, 'aren': 2, 'argp': 2, 'args': 6, 'argu': 3, 'argv': 3, 'ark_': 2, 'arni': 5, 'arse': 14, 'asdi': 1, 'ashl': 1, 'atac': 1, 'atch': 22, 'ate_': 7, 'ates': 4, 'aths': 3, 'attr': 1, 'atus': 3, 'ault': 4, 'aylo': 2, 'b_mo': 1, 'be_i': 12, 'belt': 2, 'bjec': 4, 'bool': 6, 'bsol': 1, 'buil': 2, 'by_s': 3, 'byte': 1, 'cand': 2, 'cate': 9, 'cell': 4, 'cent': 3, 'ches': 7, 'cien': 3, 'clas': 1, 'code': 1, 'codi': 1, 'coln': 1, 'colo': 37, 'comp': 2, 'corr': 7, 'coun': 19, 'cove': 2, 'crip': 3, 'ct_b': 2, 'ct_w': 1, 'cted': 5, 'ctio': 2, 'ctor': 6, 'cube': 59, 'd_ar': 3, 'd_by': 1, 'd_co': 5, 'd_pa': 2, 'd_pe': 3, 'd_te': 1, 'data': 27, 'date': 2, 'dd_a': 3, 'deEr': 1, 'defa': 4, 'defi': 3, 'dent': 1, 'der_': 2, 'derr': 1, 'ders': 5, 'desc': 1, 'dict': 12, 'dida': 2, 'dige': 5, 'ding': 1, 'dire': 3, 'disc': 2, 'dths': 3, 'dule': 1, 'dump': 1, 'dupl': 9, 'duse': 1, 'eErr': 2, 'eRep': 7, 'e_ar': 1, 'e_fi': 4, 'e_in': 12, 'e_of': 7, 'e_se': 7, 'ead_': 2, 'eade': 5, 'earc': 1, 'ecod': 1, 'ect_': 2, 'ecte': 5, 'ecto': 3, 'ed_c': 5, 'ed_p': 3, 'een_': 6, 'efau': 4, 'efic': 3, 'egat': 3, 'ells': 2, 'emEx': 1, 'en_c': 3, 'en_f': 3, 'enam': 7, 'ence': 4, 'enco': 1, 'ende': 2, 'entP': 2, 'ent_': 6, 'entr': 13, 'ents': 10, 'enum': 2, 'epor': 130, 'eque': 4, 'er_i': 2, 'er_t': 2, 'erab': 1, 'erat': 2, 'erce': 3, 'erif': 21, 'erro': 49, 'erty': 1, 'escr': 1, 'esol': 6, 'essa': 4, 'etat': 1, 'etde': 1, 'even': 33, 'exdi': 1, 'expa': 1, 'expe': 5, 'exte': 1, 'ey_c': 3, 'fact': 3, 'faul': 4, 'fici': 3, 'fied': 21, 'fiel': 3, 'file': 15, 'fina': 15, 'fini': 1, 'floa': 10, 'foun': 5, 'gate': 3, 'gest': 5, 'ggre': 3, 'glob': 4, 'gpar': 2, 'greg': 3, 'grou': 7, 'gume': 5, 'ha25': 1, 'hash': 1, 'head': 5, 'help': 3, 'hexd': 1, 'hlib': 1, 'icat': 9, 'icie': 3, 'ict_': 1, 'idat': 2, 'idth': 3, 'ied_': 3, 'ield': 3, 'ient': 3, 'ifie': 21, 'iges': 5, 'ild_': 2, 'ileR': 7, 'ile_': 1, 'ilen': 7, 'im_t': 2, 'in_b': 4, 'in_c': 2, 'inal': 15, 'inde': 15, 'inen': 1, 'ines': 8, 'ings': 5, 'init': 1, 'inpu': 6, 'inst': 14, 'iona': 15, 'ipt_': 2, 'ipti': 1, 'ique': 6, 'irec': 3, 'is_d': 2, 'is_f': 4, 'is_i': 11, 'is_n': 6, 'isco': 2, 'isfi': 1, 'isin': 14, 'item': 6, 'ject': 4, 'join': 4, 'json': 4, 'just': 1, 'k_du': 2, 'key_': 3, 'l_co': 3, 'l_en': 5, 'l_in': 2, 'labe': 18, 'lass': 1, 'ld_p': 2, 'leRe': 7, 'le__': 1, 'lena': 7, 'lica': 9, 'line': 13, 'list': 13, 'ljus': 1, 'load': 3, 'loat': 10, 'lob_': 1, 'lors': 6, 'lowe': 1, 'lt_f': 3, 'lueE': 1, 'lues': 1, 'lute': 1, 'lved': 4, 'lyze': 2, 'mExi': 1, 'm_ti': 2, 'main': 2, 'mark': 2, 'mary': 9, 'matc': 22, 'math': 1, 'mber': 6, 'me__': 7, 'me_s': 7, 'ment': 5, 'mera': 2, 'mess': 4, 'mmar': 9, 'modu': 1, 'mpil': 2, 'n_bo': 4, 'n_co': 2, 'n_cu': 3, 'n_fi': 3, 'nal_': 7, 'naly': 2, 'name': 52, 'narg': 1, 'ncod': 1, 'nden': 1, 'nder': 2, 'ndex': 14, 'ndid': 2, 'ndus': 1, 'neno': 1, 'ning': 5, 'niqu': 6, 'nite': 1, 'nput': 6, 'nsta': 14, 'ntPa': 2, 'nt_c': 6, 'nted': 3, 'ntri': 5, 'ntry': 8, 'numb': 6, 'nume': 2, 'oads': 1, 'ob_m': 1, 'obje': 4, 'odeE': 1, 'odin': 1, 'odul': 1, 'olno': 1, 'olor': 37, 'olut': 1, 'olve': 6, 'ompi': 2, 'onal': 15, 'oper': 1, 'orre': 7, 'orte': 21, 'orts': 19, 'otal': 3, 'ound': 5, 'ount': 19, 'over': 2, 'ower': 1, 'pand': 1, 'pare': 2, 'pars': 12, 'path': 33, 'payl': 2, 'pect': 5, 'pend': 11, 'perc': 3, 'pert': 1, 'pile': 2, 'plic': 9, 'port': 130, 'ppen': 11, 'prin': 3, 'prop': 1, 'pt_d': 2, 'ptio': 16, 'puts': 6, 'quen': 4, 'r_in': 2, 'r_te': 2, 'rabl': 1, 'rang': 1, 'rate': 2, 'rcen': 3, 'read': 2, 'rect': 10, 'rega': 3, 'rend': 2, 'rent': 2, 'repo': 123, 'reso': 6, 'rgpa': 2, 'rgum': 5, 'rict': 1, 'ries': 5, 'rifi': 21, 'rint': 3, 'ript': 3, 'rk_d': 2, 'rnin': 5, 'rope': 1, 'rors': 5, 'roup': 7, 'rows': 5, 'rrec': 7, 'rror': 54, 'rse_': 3, 'rser': 9, 'rstr': 1, 'rted': 21, 's_di': 2, 's_fi': 4, 's_in': 11, 's_nu': 6, 'sage': 4, 'scov': 2, 'scri': 3, 'sdic': 1, 'se_a': 1, 'se_f': 2, 'sear': 1, 'seed': 22, 'seen': 10, 'self': 2, 'seta': 1, 'setd': 1, 'sfin': 1, 'sha2': 1, 'shli': 1, 'sim_': 2, 'sins': 14, 'solu': 1, 'solv': 6, 'sort': 21, 'ssag': 4, 'stan': 14, 'stat': 3, 'stde': 1, 'stem': 1, 'stri': 2, 'summ': 9, 'tPar': 2, 't_bo': 2, 't_co': 6, 't_di': 2, 't_fa': 3, 't_wa': 1, 'tacl': 1, 'tal_': 3, 'tanc': 14, 'tatt': 1, 'tatu': 3, 'tche': 7, 'tdef': 1, 'tder': 1, 'te_o': 7, 'ted_': 5, 'temE': 1, 'tems': 3, 'tend': 1, 'tera': 1, 'text': 3, 'time': 2, 'tion': 18, 'tory': 6, 'tota': 3, 'tric': 1, 'trie': 5, 'trip': 1, 'type': 6, 'ube_': 12, 'ubes': 33, 'ueEr': 1, 'uenc': 4, 'uild': 2, 'ult_': 3, 'umbe': 6, 'umen': 5, 'umer': 2, 'umma': 9, 'umps': 1, 'uniq': 6, 'unte': 3, 'unts': 16, 'upli': 9, 'user': 1, 'vali': 6, 'valu': 31, 'vent': 33, 'ver_': 2, 'veri': 21, 'warn': 8, 'widt': 3, 'xdig': 1, 'xpan': 1, 'xpec': 5, 'xten': 1, 'y_co': 3, 'y_se': 3, 'yloa': 2, 'yste': 1, 'ytes': 1, 'yze_': 2, 'ze_f': 2}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

    def walk(node):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                               ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return out


def quadgrams(identifier):
    return [identifier[i:i + 4] for i in range(len(identifier) - 3)]


def all_quadgrams():
    out = []
    for identifier in identifier_stream():
        out += quadgrams(identifier)
    return out


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-quadgram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-quadgram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_quadgram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_quadgram_totals_exact():
    quads = all_quadgrams()
    counts = Counter(quads)
    assert len(quads) == EXPECTED_TOTAL_QUADGRAMS
    assert len(counts) == EXPECTED_DISTINCT_QUADGRAMS
    assert max(counts.values()) == EXPECTED_MAX_QUADGRAM_FREQ
    assert len(EXPECTED_QUADGRAM_COUNTS) == EXPECTED_DISTINCT_QUADGRAMS
    assert max(EXPECTED_QUADGRAM_COUNTS.values()) \
        == EXPECTED_MAX_QUADGRAM_FREQ


def test_analyze_results_identifier_quadgram_no_quadgram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 4) == EXPECTED_NO_QUADGRAM
    assert sum(1 for x in ids if not quadgrams(x)) == EXPECTED_NO_QUADGRAM


def test_analyze_results_identifier_quadgram_distribution_exact():
    assert dict(sorted(Counter(all_quadgrams()).items())) \
        == EXPECTED_QUADGRAM_COUNTS
    assert sum(EXPECTED_QUADGRAM_COUNTS.values()) \
        == EXPECTED_TOTAL_QUADGRAMS
    assert all(len(key) == 4 for key in EXPECTED_QUADGRAM_COUNTS)
    assert all(value > 0 for value in EXPECTED_QUADGRAM_COUNTS.values())


def test_analyze_results_identifier_quadgram_probes():
    assert quadgrams("abcdef") == ["abcd", "bcde", "cdef"]
    assert quadgrams("abcd") == ["abcd"]
    assert quadgrams("abc") == []
    assert quadgrams("") == []
    assert quadgrams("AbCdEf") == ["AbCd", "bCdE", "CdEf"]
    assert quadgrams("a_b_c") == ["a_b_", "_b_c"]


def test_analyze_results_identifier_quadgram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_analyze_results_doc_identifier_quadgram_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
