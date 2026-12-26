"""Static FILE_MAP contract (Delta #445). Agent 16, 2026-12-26 EET."""
import pathlib,re
T=(pathlib.Path(__file__).resolve().parents[1]/"FILE_MAP.md").read_text()
def test_contract():
    for s in ["Issue #31","قراءة أسماء الملفات والتوثيق فقط، دون تشغيل أي كود","agent15-file-map",
      "668459454d1f55ad2810207f7ee0ed28f1777977","قائمة غير مقصوصة","Agent 15 · 2026-12-24 (Cairo)",
      "علامة «مستنتج من الاسم» تعني أن التوثيق المقروء لا يشرح الملف",
      "فيها 23 ملفًا قبل إضافة هذه الخريطة","plugin/libDeltaControl.so","results/delta_gazebo_h264.mp4",
      "/tmp/delta_gz_plugins/*","`run.sh` لا يبنيه",
      "ملفان مسؤوليتهما مستنتجة من الاسم فقط (`analyze_results.py`",
      "و`validate_world.py`)؛ توثيقهما في RUNBOOK أو README يغلق هذه الفجوة",
      "مبنية على قائمة الملفات والتوثيق فقط؛ لم يُفتح كود أي سكربت ولم يُشغَّل شيء",
      "خارج إثبات","القائمة لقطة عند أساس الفرع المذكور أعلاه؛ ملفات تُضاف لاحقًا تحتاج",
      "عدّل المصدر لا المولّد","README.md` و`RUNBOOK.md` معًا","KINEMATICS_NOTES.md` واختبارات `tests/test_kinematics.py`"]:
        assert s in T, s
    for pat in [r"map is (current|up-to-date|complete)",r"inferred.*(confirmed|verified)",
      r"code was (opened|read|run)",r"simulation (was )?(run|verified)",r"generated files are present",
      r"later files are already covered",r"الخريطة (حالية|محدثة|كاملة)",r"مستنتج.*(مؤكد|تم التحقق)",
      r"(current|complete|up-to-date).{0,30}(map|tree)",r"(confirmed|verified).{0,30}inferred",
      r"(opened|read|ran).{0,20}code",r"sim(ulation)?.{0,20}(verified|run)",
      r"generated.{0,20}(present|in tree)",r"later files.{0,20}covered"]:
        assert not re.search(pat,T,re.I), pat
if __name__=="__main__":
    test_contract();print("PASS FILE_MAP contract")
