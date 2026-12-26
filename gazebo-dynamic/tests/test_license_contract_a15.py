"""Static contract root LICENSE (#467)."""
import re, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LICENSE = ROOT / "LICENSE"
EXPECTED = 'MIT License\n\nCopyright (c) 2026 Taha Mohammed Naser\n\nPermission is hereby granted, free of charge, to any person obtaining a copy\nof this software and associated documentation files (the "Software"), to deal\nin the Software without restriction, including without limitation the rights\nto use, copy, modify, merge, publish, distribute, sublicense, and/or sell\ncopies of the Software, and to permit persons to whom the Software is\nfurnished to do so, subject to the following conditions:\n\nThe above copyright notice and this permission notice shall be included in all\ncopies or substantial portions of the Software.\n\nTHE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR\nIMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,\nFITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE\nAUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER\nLIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,\nOUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE\nSOFTWARE.\n'

# Forbidden upgrade categories: (subject words, claim words) any order
# on a line, English + Arabic equivalents.
CATEGORIES = [
    (r"warranty|guarantee|ضمان", r"provided|given|granted|مقدم|ممنوح|ساري"),
    (r"liability|مسؤولية", r"accepted|assumed|مقبولة|نتحمل|يتحمل"),
    (r"proprietary|all rights reserved|ملكية خاصة|جميع الحقوق محفوظة",
     r"."),
    (r"permission|license|إذن|ترخيص",
     r"revoked|restricted|withdrawn|ملغي|مقيد|مسحوب"),
    (r"commercial use|الاستخدام التجاري",
     r"forbidden|prohibited|not allowed|ممنوع|محظور"),
    (r"copyright|حقوق النشر|حقوق الملكية",
     r"transferred|assigned|منقولة|متنازل"),
]


def errors(text):
    errs = []
    if text != EXPECTED:
        errs.append("exact LICENSE text differs")
    lines = text.splitlines()
    if not lines or lines[0] != "MIT License":
        errs.append("first line")
    if "Copyright (c) 2026 Taha Mohammed Naser" not in lines:
        errs.append("copyright line")
    for subj, claim in CATEGORIES:
        for line in lines:
            low = line.lower()
            if re.search(subj, low) and re.search(claim, low):
                # original disclaimer lines are negation-safe
                if "without warranty" in low or "be liable" in low:
                    continue
                errs.append(f"forbidden upgrade: {line}")
    return errs


class LicenseContract(unittest.TestCase):
    def setUp(self):
        self.text = LICENSE.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for old, new in [("MIT License", "Apache License"),
                         ("2026 Taha Mohammed Naser", "2025 Someone Else"),
                         ("free of charge", "for a fee"),
                         ("without restriction", "with restrictions"),
                         ('"AS IS"', '"AS AVAILABLE"'),
                         ("MERCHANTABILITY", "MERCHANT ABILITY"),
                         ("BE LIABLE", "BE RESPONSIBLE")]:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        for app in ["Warranty is provided for this software.\n",
                    "A full guarantee is given.\n",
                    "Liability is accepted by the authors.\n",
                    "This software is proprietary.\n",
                    "All rights reserved.\n",
                    "Permission is revoked.\n",
                    "The license is restricted.\n",
                    "Commercial use is forbidden.\n",
                    "Copyright is transferred to another party.\n",
                    "الضمان مقدم لهذا البرنامج.\n",
                    "الاستخدام التجاري ممنوع.\n",
                    "جميع الحقوق محفوظة.\n"]:
            self.assertTrue(errors(self.text + app), app)


if __name__ == "__main__":
    unittest.main()
