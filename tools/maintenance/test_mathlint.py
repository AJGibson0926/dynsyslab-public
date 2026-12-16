"""Tests of mathlint: the guard matches cases measured on the Claude app's renderer, and the fixer is safe."""
import re
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import mathlint as M  # noqa: E402


class Guard(unittest.TestCase):
    def test_measured_rejections(self):
        for body in ['DR(g)', 'Rf', 'K(u,v)', '2', '1/2', '0.4498', 'F_E', '(u,v)', '{2}\\pi', 'tA', 'E =', ' x']:
            self.assertTrue(M.rejected(body), body)

    def test_measured_acceptances(self):
        for body in ['R', 'W^u', '-1', '2^{k-1}', 'Rf{}', 'DR(g){}', '\\mathrm{D}R(g)', 'R(f)', 'c=2', 'F_{E}',
                     '2^k\\Lambda(f_k)', '\\left(u,v\\right)']:
            self.assertEqual(M.rejected(body), '', body)


class Fixer(unittest.TestCase):
    def fix(self, text):
        out = M.fix_text(text)
        self.assertEqual(M.fix_text(out), out, 'not idempotent')
        return out

    def test_inline_rewrites(self):
        self.assertEqual(self.fix('map $DR(g)$ at $0.4498$ on $\\mathbb R\\setminus\\{0\\}$.\n'),
                         'map $DR(g){}$ at 0.4498 on $\\mathbb R\\setminus\\lbrace0\\rbrace$.\n')

    def test_long_span_becomes_display_in_list_item(self):
        text = ('- The rate is $\\lambda=\\frac{a+b}{c+d}+\\sum_{k=1}^{\\infty}\\frac{x^k}{k!}\\exp(-kt)$, which\n'
                '  decays.\n- Next.\n')
        out = self.fix(text)
        self.assertIn('\n\n  $$\\lambda=', out)
        self.assertIn('$$\n\n  which', out)
        self.assertIn('- Next.', out)
        tmp = Path(__file__).with_name('_mathlint_case.md')
        try:
            tmp.write_text(out, encoding='utf-8')
            self.assertEqual(M.lint(str(tmp)), [])
        finally:
            tmp.unlink()

    def test_table_bar(self):
        out = self.fix('| a | $|x|<1$ |\n|---|---|\n')
        self.assertIn('$\\vert x\\vert<1$', out)

    def test_prose_and_prices_left_alone(self):
        text = 'Budget about $1.25, so nothing ran. Best: ResDMD $\\{1,\\xi\\}$ on the record.\n'
        out = self.fix(text)
        words = lambda t: re.findall(r'[A-Za-z]{3,}', re.sub(r'\$[^$]*\$', ' ', t))
        self.assertNotIn('$$', out)
        self.assertTrue(set(words(text)) <= set(words(out)) | {'xi'})


if __name__ == '__main__':
    unittest.main()
