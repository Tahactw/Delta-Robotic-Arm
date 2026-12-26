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
      r"generated.{0,20}(present|in tree)",r"later files.{0,20}covered",
      r"(up.to.date|current|complete|comprehensive|exhaustive).{0,40}(map|tree|list|file)",
      r"(map|tree|list).{0,40}(up.to.date|current|complete|comprehensive)",
      r"(confirmed|verified|validated).{0,40}(inferred|responsibilit)",
      r"(inferred|responsibilit).{0,40}(confirmed|verified|validated)",
      r"(opened|read|ran|executed|inspected).{0,30}(code|script)",
      r"(code|script).{0,30}(opened|read|ran|executed|inspected)",
      r"sim(ulation)?.{0,30}(verified|validated|run|executed)",
      r"(verified|validated).{0,30}sim(ulation)?",
      r"generated.{0,30}(present|included|in (the )?tree|committed)",
      r"(present|included).{0,30}generated",
      r"later files?.{0,30}(covered|included|documented)",
      r"(covered|included).{0,30}later files?",
      r"internal.{0,30}(imports?|relations?).{0,30}(proven|verified|confirmed)",
      r"(imports?|relations?).{0,30}(proven|verified)",
      r"\u0627\u0644\u062e\u0631\u064a\u0637\u0629.{0,30}(\u062d\u0627\u0644\u064a\u0629|\u0645\u062d\u062f\u062b\u0629|\u0643\u0627\u0645\u0644\u0629)",
      r"(خريطة|قائمة).{0,30}(حالية|محدثة|كاملة|شاملة)",
      r"(حالية|محدثة|كاملة|شاملة).{0,30}(خريطة|قائمة)",
      r"(مستنتج|مسؤولية).{0,30}(مؤكد|تم التحقق|موثق)",
      r"(مؤكد|تم التحقق).{0,30}(مستنتج|مسؤولية)",
      r"(فتحنا|قرأنا|شغّلنا|تم فتح|تم تشغيل).{0,30}(كود|سكربت)",
      r"(كود|سكربت).{0,30}(تم فتحه|تم تشغيله)",
      r"محاكاة.{0,30}(تم التحقق منها|موثقة)",
      r"(تم التحقق).{0,30}محاكاة",
      r"(مولّد موجود|مولّد في الشجرة|ملفات مولّدة موجودة)",
      r"ملفات لاحقة.{0,30}(مغطاة|موثقة)",
      r"(استيراد|علاقات).{0,30}(مثبت|مؤكد)",]:
        assert not re.search(pat,T,re.I), pat
if __name__=="__main__":
    test_contract();print("PASS FILE_MAP contract")
