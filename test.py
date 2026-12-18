import math
import os
import subprocess
import unittest

exe = os.path.join(os.path.dirname(__file__), 'lab4.exe' if os.name == 'nt' else 'lab4')

def run(*args):
    return subprocess.run([exe, *args], text=True, capture_output=True)

class Lab4Tests(unittest.TestCase):
    def test_derivative_construction(self):
        p = run('parse', '(x^3+2*x)`x')
        self.assertEqual(p.returncode, 0, p.stderr+p.stdout)
        self.assertIn('(^ x 2)', p.stdout)
    def test_diff(self):
        p=run('diff','x^3','x')
        self.assertEqual(p.returncode,0)
        self.assertIn('3',p.stdout)
    def test_trie(self):
        p=run('eval','x^2+y','x=3','y=2')
        self.assertEqual(p.returncode,0)
        self.assertAlmostEqual(float(p.stdout),11)
    def test_missing_var(self):
        p=run('eval','x+y','x=2')
        self.assertIn('missing',p.stdout)
    def test_domain(self):
        p=run('eval','ln(x)','x=-1')
        self.assertIn('undefined',p.stdout)
    def test_invalid_syntax(self):
        p=run('parse','x+*y')
        self.assertNotEqual(p.returncode,0)
    def test_zeta_even(self):
        p=run('zeta2','1')
        self.assertEqual(p.returncode,0)
        self.assertAlmostEqual(float(p.stdout.splitlines()[0].split('=')[1]),math.pi**2/6,places=11)
    def test_zeta_three(self):
        p=run('zeta3','0.0001')
        self.assertEqual(p.returncode,0)
        v=float(p.stdout.split(';')[0].split('~')[1])
        self.assertLess(abs(v-1.202056903159594),1e-4)
    def test_validate(self):
        p=run('validate')
        self.assertEqual(p.returncode,0,p.stdout)
        self.assertEqual(p.stdout.count('PASS'),10)



# Additional tests for the revised, AST-based coefficient extraction.
class NewRequirementsTests(unittest.TestCase):
    def test_bernoulli_from_ast(self):
        p = run('coeff', 'bernoulli', '4')
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertAlmostEqual(float(p.stdout.split('Sequence value = ')[1]), -1/30, places=12)

    def test_harmonic_from_ast(self):
        p = run('coeff', 'harmonic', '5')
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertAlmostEqual(float(p.stdout.split('Sequence value = ')[1]), 137/60, places=12)

    def test_zeta_even_precision_argument(self):
        p = run('zeta2', '2', '0.000001')
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertAlmostEqual(float(p.stdout.splitlines()[0].split('=')[1]),
                               math.pi**4 / 90, places=11)

    def test_batch_input(self):
        p = run('batch', os.path.join(os.path.dirname(__file__), 'demo_input.txt'))
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertIn('Batch completed; errors: 0', p.stdout)

    def test_zeta_three_rejects_bad_epsilon(self):
        self.assertNotEqual(run('zeta3', '-0.01').returncode, 0)

    def test_cli_without_arguments_prompts(self):
        p = subprocess.run([exe], input='exit\n', text=True, capture_output=True)
        self.assertEqual(p.returncode, 0)
        self.assertIn('Enter command >', p.stdout)

if __name__ == "__main__":
    unittest.main()
