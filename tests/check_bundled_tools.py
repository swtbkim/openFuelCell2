#!/usr/bin/env python3
"""Check that tutorial-bundled mesh helpers match the shared run/tools copies.

Each tutorial ships tools/prepare_case.py and tools/partition_case.py so a
copied case runs on its own. Only the '# Example' usage comment may differ: a
bundled copy shows the case-local invocation. No filesystem changes are made.
"""
from pathlib import Path
import sys
import unittest

HELPERS = ('prepare_case.py', 'partition_case.py')


def local_example(name):
    return f'# Example inside this case: python3 tools/{name} --case .'


def body(text):
    """Return the helper text without its usage-example comment lines."""
    return [line for line in text.splitlines() if not line.startswith('# Example')]


def problems(shared, bundled, name):
    """Return messages for one bundled helper compared with its shared copy."""
    result = []
    if body(bundled) != body(shared):
        result.append('differs from run/tools beyond the usage comment')
    if local_example(name) not in bundled.splitlines():
        result.append(f'lacks the case-local usage line: {local_example(name)}')
    return result


class BundledToolTests(unittest.TestCase):
    shared = '#!/usr/bin/env python3\n# Example: python3 run/tools/x.py\ncode = 1\n'

    def test_matching_copy(self):
        bundled = '#!/usr/bin/env python3\n' + local_example('x.py') + '\ncode = 1\n'
        self.assertEqual(problems(self.shared, bundled, 'x.py'), [])

    def test_changed_code(self):
        bundled = '#!/usr/bin/env python3\n' + local_example('x.py') + '\ncode = 2\n'
        self.assertEqual(len(problems(self.shared, bundled, 'x.py')), 1)

    def test_shared_usage_line(self):
        self.assertEqual(len(problems(self.shared, self.shared, 'x.py')), 1)


def main():
    run = Path(__file__).resolve().parents[1] / 'run'
    errors = 0
    count = 0
    for name in HELPERS:
        shared = (run / 'tools' / name).read_text()
        for copy in sorted(run.glob(f'**/tools/{name}')):
            if copy.parent == run / 'tools':
                continue
            count += 1
            for message in problems(shared, copy.read_text(), name):
                errors += 1
                print(f'{copy.relative_to(run.parent)}: {message}', file=sys.stderr)
    if errors:
        print('Copy run/tools helpers into each tutorial with the case-local usage line.',
              file=sys.stderr)
        return 1
    print(f'Checked {count} bundled helpers: all match run/tools.')
    return 0


if __name__ == '__main__':
    if '--self-test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        sys.exit(main())
