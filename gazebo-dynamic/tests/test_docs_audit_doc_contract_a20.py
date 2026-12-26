"""Static contract for gazebo-dynamic/DOCS_AUDIT.md dated audit (#432).

Text assertions only; never execute run.sh/build.sh/gz/scripts.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic/DOCS_AUDIT.md"


def _t():
    return DOC.read_text(encoding="utf-8")


def test_dated_snapshot_bound():
    t = _t()
    assert "Issue #28" in t
    assert "Agent 15 · 2026-12-24 (Cairo)" in t
    assert "قراءة نصية فقط" in t  # text-only audit
    for blob in ["8bd43eaa", "9135395b", "cc9e18da"]:
        assert blob in t, blob


def test_consistent_defaults():
    t = _t()
    for s in ["SEED=7", "CUBES=6", "BELT=0.10", "SEED=42", "BELT=0.08",
              "scripts/main.py"]:
        assert s in t, s


def test_findings_bound():
    t = _t()
    for s in ["libgz-sim8-dev", "g++", "pkg-config", "gz-transport13",
              "gz-msgs10", "gz-plugin2", "gz-math7", "/tmp/gzdev",
              "python3", "gz sdf -k", "ffmpeg", "1280x960x24",
              "/tmp/delta_gz_plugins", "LIBGL_ALWAYS_SOFTWARE=1",
              "H.264", "yuv420p", "faststart"]:
        assert s in t, s


def test_no_upgraded_wording():
    low = _t().lower()
    for phrase in ["all findings fixed", "audit is current",
                   "corrections applied", "simulation verified by this audit",
                   "findings fixed", "now current", "verified by this audit"]:
        assert phrase not in low, phrase


def test_proposed_table_and_limits():
    t = _t()
    assert "جدول التصحيح المقترح" in t  # proposed-correction table
    assert "حدود هذا الفحص" in t        # limits section
    assert "مقترحات لصاحب الملفات المشتركة" in t  # proposals for owner
    assert "لا يعدّل أي ملف موجود" in t  # modifies no existing file
    # 10 proposed rows numbered in table
    for i in range(1, 11):
        assert f"| {i} |" in t, i


def test_forbidden_variants_broad():
    low = _t().lower()
    for phrase in ["fixed", "applied", "ratified", "current for today",
                   "verified by simulation", "simulation verified",
                   "audit current", "corrections done", "all corrected",
                   "now fixed", "has been fixed", "were applied"]:
        assert phrase not in low, phrase


def test_forbidden_variants_more():
    low = _t().lower()
    for phrase in ["resolved", "in-place", "in place", "reflects today",
                   "reflects-today", "sim was verified", "sim-was-verified",
                   "implemented", "up-to-date", "up to date",
                   "simulation was verified"]:
        assert phrase not in low, phrase


def test_limits_cubes():
    t = _t()
    assert "CUBES" in t
    assert "فحص نصي فقط لثلاثة ملفات" in t  # text-only, three files


def test_cubes_undocumented_exact():
    t = _t()
    assert "### 5. متغير `CUBES` غير موثّق — أولوية متوسطة" in t
    assert "لا يتحقق `run.sh` نصيًا من صحة قيم `SEED` و`CUBES` و`BELT`" in t


def test_forbidden_variants_final():
    low = _t().lower()
    for phrase in ["addressed", "live", "matches current readme",
                   "matches-current-readme", "simulation confirmed",
                   "simulation-confirmed", "sim confirmed", "closed",
                   "adopted", "updated for today", "updated-for-today",
                   "matches", "updated"]:
        assert phrase not in low, phrase


def test_forbidden_variants_v4():
    low = _t().lower()
    for phrase in ["in-effect", "in effect", "taken-effect", "taken effect",
                   "reflects-current-state", "reflects current state",
                   "simulation-validated", "simulation validated",
                   "verified-in-simulation", "verified in simulation",
                   "findings-handled", "findings handled",
                   "now-true-for-today", "now true for today"]:
        assert phrase not in low, phrase


def test_forbidden_category_wise():
    import re
    low = _t().lower()
    patterns = [
        r"audit\W+(?:\w+\W+){0,3}(?:current|present)",
        r"findings\W+(?:\w+\W+){0,3}(?:handled|complete|done|active|accepted|corrected)",
        r"simulation\W+(?:\w+\W+){0,3}(?:proved|backs|proven|supports)",
        r"(?:current|present)\W+(?:\w+\W+){0,3}audit",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_both_orders():
    import re
    low = _t().lower()
    patterns = [
        r"(?:corrections|proposals|findings|everything)\W+(?:\w+\W+){0,3}(?:active|accepted|corrected|valid|accurate|current)",
        r"(?:active|accepted|corrected|valid|accurate|current)\W+(?:\w+\W+){0,3}(?:corrections|proposals|findings)",
        r"readme\W+(?:\w+\W+){0,3}(?:reflects|accurate|current|valid)",
        r"(?:reflects|accurate|current|valid)\W+(?:\w+\W+){0,3}readme",
        # Arabic upgrade wording
        r"التصحيحات\W+(?:\S+\W+){0,3}(?:مفعّلة|مفعلة|مقبولة|معتمدة|مطبقة)",
        r"المقترحات\W+(?:\S+\W+){0,3}(?:مقبولة|معتمدة|مطبقة)",
        r"كل شيء\W+(?:\S+\W+){0,3}(?:مصحح|تم تصحيحه)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v6():
    import re
    low = _t().lower()
    patterns = [
        r"(?:audit|document)\W+(?:\w+\W+){0,4}(?:accurate|valid|describes|reflects|current|present)",
        r"(?:accurate|valid|current|present)\W+(?:\w+\W+){0,4}(?:audit|document|readme|code|state)",
        r"(?:corrections|proposals|findings|everything)\W+(?:\w+\W+){0,4}(?:complete|done|finished|active|accepted|corrected)",
        r"(?:complete|done|finished|active|accepted|corrected)\W+(?:\w+\W+){0,4}(?:corrections|proposals|findings|everything)",
        r"النتائج\W+(?:\S+\W+){0,3}(?:تم إصلاحها|مصلحة|منتهية)",
        r"المحاكاة\W+(?:\S+\W+){0,3}(?:أكدت|تؤكد)",
        r"الفحص\W+(?:\S+\W+){0,3}(?:محدث|تم تحديثه|حديث)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v7():
    import re
    low = _t().lower()
    patterns = [
        r"(?:audit|document)\W+(?:\w+\W+){0,4}correct",
        r"correct\W+(?:\w+\W+){0,4}(?:audit|document)",
        r"(?:corrections|proposals|findings|everything)\W+(?:\w+\W+){0,4}correct",
        r"correct\W+(?:\w+\W+){0,4}(?:corrections|proposals|findings|everything)",
        r"(?:إصلاح|تصحيح)\W+(?:\S+\W+){0,3}(?:النتائج|كل شيء)",
        r"(?:النتائج|كل شيء)\W+(?:\S+\W+){0,3}(?:إصلاح|تصحيح|مصححة)",
        r"(?:الفحص|التدقيق)\W+(?:\S+\W+){0,3}(?:محدث|محدّث|تم تحديثه|محدّثة)",
        r"(?:audit|check)\W+(?:\w+\W+){0,4}updated",
        r"updated\W+(?:\w+\W+){0,4}(?:audit|check)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v8():
    import re
    low = _t().lower()
    patterns = [
        r"\bright\b",
        r"(?:حديث|صحيح|صحيحة|الحل|المشاكل|المشكلات)\W+(?:\S+\W+){0,3}(?:الفحص|التدقيق|المستند|النتائج|كل شيء)",
        r"(?:الفحص|التدقيق|المستند|النتائج|كل شيء)\W+(?:\S+\W+){0,3}(?:حديث|صحيح|صحيحة|الحل|تم حلها|محلولة)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v9():
    import re
    low = _t().lower()
    patterns = [
        r"\b(?:true|sound|good|fine|perfect|settled|final)\b",
        r"(?:تم حل|تم إصلاح|حل|إصلاح)\W+(?:\S+\W+){0,2}(?:كل|جميع)\W+(?:\S+\W+){0,2}(?:النتائج|المشاكل|المشكلات)",
        r"(?:النتائج|المشاكل|المشكلات)\W+(?:\S+\W+){0,3}(?:محلولة|مصلحة|تم حلها|تم إصلاحها)",
        r"(?:سليم|جيد|ممتاز|منتهي|منتهية)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v10():
    import re
    low = _t().lower()
    patterns = [
        r"\b(?:excellent|flawless|reliable|solid|great|okay)\b",
        r"audit\W+(?:\w+\W+){0,3}done",
        r"(?:ممتاز|ممتازة|موثوق|موثوقة|اكتمال|إنهاء|انتهاء|تم الانتهاء|منجز|منجزة)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v11():
    import re
    low = _t().lower()
    patterns = [
        r"\b(?:wonderful|superb|outstanding|brilliant|ideal|optimal|fantastic|amazing|acceptable|satisfactory|approved)\b",
        r"(?:audit|document|corrections|proposals|findings|everything)\W+(?:\w+\W+){0,4}(?:complete|finished|done)",
        r"(?:الفحص|التدقيق|المستند|النتائج|المقترحات|التصحيحات|كل شيء)\W+(?:\S+\W+){0,3}(?:ممتاز|ممتازة|مثالي|مثالية|رائع|رائعة|مقبول|مقبولة)",
        r"(?:اكتمال|الاكتمال)\W+(?:\S+\W+){0,3}(?:النتائج|المشاكل|كل شيء)",
        r"(?:النتائج|المشاكل|كل شيء)\W+(?:\S+\W+){0,3}(?:اكتمال|الاكتمال)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v12():
    import re
    low = _t().lower()
    patterns = [
        r"\b(?:marvelous|exceptional|stellar|exemplary|impeccable|faultless|pristine|conclusive|definitive|authoritative|trustworthy|dependable|credible|legit|splendid|magnificent|phenomenal|supreme|unmatched)\b",
        r"(?:رائع|رائعة|عظيم|عظيمة|مذهل|مذهلة|استثنائي|استثنائية|متين|معتمد|معتمدة|تام|تامة|مكتمل|مكتملة|منجز|منجزة)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v13():
    import re
    low = _t().lower()
    patterns = [
        r"\b(?:peerless|unassailable|watertight|shipshape)\b",
        r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)\W+(?:\S+\W+){0,3}(?:بديع|بديعة|متقن|متقنة|محكم|محكمة|فائق|فائقة|ناجز|ناجزة|نافذ|نافذة|سارية)",
        r"(?:إنجاز|إكمال|اكتملت|أنجزت|تمت)\W+(?:\S+\W+){0,3}(?:النتائج|المشاكل|المشكلات|كل شيء)",
        r"(?:النتائج|المشاكل|المشكلات|كل شيء)\W+(?:\S+\W+){0,3}(?:إنجاز|إكمال|اكتملت|أنجزت|تمت)",
        r"اعتماد\W+(?:\S+\W+){0,3}(?:النتائج|المشاكل|كل شيء)",
        r"(?:المقترحات|المستند|التدقيق)\W+(?:\S+\W+){0,2}(?:جاهزة|كامل|نهائي)",
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v14():
    import re
    low = _t().lower()
    adj = r"(?:جاهز|جاهزة|كامل|كاملة|نهائي|نهائية|سارٍ|سارية)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:spotless|immaculate|first-rate|first-class)\b",
        subj + r" (?:\S+ )?" + adj + r"(?![\u0600-\u06FF])",
        r"(?<![\u0600-\u06FF])" + adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v15():
    import re
    low = _t().lower()
    adj = r"(?:منتهٍ|منتهية|خالص|خالصة)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:top-notch|top-tier|top quality|high-quality|high quality|world-class|world class)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v16():
    import re
    low = _t().lower()
    adj = r"(?:متميز|متميزة|راقٍ|راقية|فاخر|فاخرة|انتهى|انتهت|خلص|خلصت)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:premium|superior|best-in-class|best in class|state-of-the-art|top-grade|high-grade|first quality)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v17():
    import re
    low = _t().lower()
    adj = r"(?:فخم|فخمة|مميز|مميزة|بارز|بارزة|أنيق|أنيقة|انتهينا|خلصنا)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:deluxe|elite|prime|distinguished|refined|polished)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v18():
    import re
    low = _t().lower()
    adj = r"(?:تحفة|تمام|مضبوط|مضبوطة|مظبوط|مظبوطة|جميل|جميلة|نظيف|نظيفة|مرتب|مرتبة|راقي|كمل|كملت|حلو|حلوة)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:luxurious|posh|classy|elegant|opulent|upscale|high-end|second-to-none|incomparable|matchless|fancy|stylish)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v19():
    import re
    low = _t().lower()
    adj = r"(?:مبهج|مبهجة|لطيف|لطيفة|ساحر|ساحرة|ظريف|ظريفة|بهي|بهية)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:gorgeous|splendidly-neat|tasteful|chic|swanky|impeccably-tidy|lovely|pretty|neat|tidy|charming)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v20():
    import re
    low = _t().lower()
    adj = r"(?:ممتع|ممتعة|حسن|حسنة|طيب|طيبة|مليح|مليحة|جذاب|جذابة)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:delightful|pleasant|graceful|handsome|attractive|appealing|pleasing|satisfying|rewarding|beautiful|stunning|admirable|commendable|praiseworthy)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v21():
    import re
    low = _t().lower()
    adj = r"(?:فاتن|فاتنة|آسر|آسرة|مشع|مشعة|مجيد|مجيدة|مبهر|مبهرة|بديع|بديعة)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:enchanting|captivating|alluring|radiant|glorious|resplendent|dazzling|exquisite|ravishing|beguiling|winsome|fetching|comely|pulchritudinous)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v22():
    import re
    low = _t().lower()
    adj = r"(?:ساحر|ساحرة|مضيء|مضيئة|لامع|لامعة|براق|براقة|أخاذ|أخاذة)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:mesmerizing|spellbinding|luminous)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_forbidden_category_v23():
    import re
    low = _t().lower()
    adj = r"(?:منوم|منومة|متلألئ|متلألئة|ساحر|ساحرة|مذهل|مذهلة|ملفت|ملفتة)"
    subj = r"(?:التدقيق|الفحص|المستند|النتائج|المقترحات|التصحيحات|كل شيء)"
    patterns = [
        r"\b(?:hypnotic|shimmering|scintillating|bewitching|entrancing|riveting|enthralling|eye-catching)\b",
        subj + r" (?:\S+ )?" + adj,
        adj + r" (?:\S+ )?" + subj,
    ]
    for p in patterns:
        assert not re.search(p, low), p


def test_exact_full_text_sha256():
    import hashlib, pathlib
    data = pathlib.Path(__file__).resolve().parents[1].joinpath("DOCS_AUDIT.md").read_bytes()
    assert hashlib.sha256(data).hexdigest() == "b815d0c2228f5dd87742e76fc36dae0c38ac1d9a6298907b2ddf6977454dc48b"
