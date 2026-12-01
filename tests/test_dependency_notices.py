"""Stdlib-only tests: nested VTK notices must not be lost.
SPDX-License-Identifier: GPL-3.0-or-later
"""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

script = Path(__file__).resolve().parents[1] / 'src/scripts/collect_dependency_notices.py'
spec = importlib.util.spec_from_file_location('notices', script)
notices = importlib.util.module_from_spec(spec)
spec.loader.exec_module(notices)


class NoticeTests(unittest.TestCase):
    def test_nested_vtk_licences_and_exact_version(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            installed = root / 'installed'
            (installed / 'vcpkg').mkdir(parents=True)
            (installed / 'vcpkg/status').write_text('Package: vtk\nVersion: 9.3.0-pv5.12.1\nPort-Version: 18\nArchitecture: x64-windows\nStatus: install ok installed\n', encoding='utf-8')
            share = installed / 'x64-windows/share/vtk'
            (share / 'licenses/component').mkdir(parents=True)
            (share / 'copyright').write_text('See licenses', encoding='utf-8')
            (share / 'licenses/component/terms.txt').write_text('Nested terms', encoding='utf-8')
            repo = root / 'repo'
            (repo / 'src/tetgen').mkdir(parents=True)
            for name in ('licence.txt', 'gpl.txt', 'fdl-1.3.txt', 'src/tetgen/LICENSE'):
                (repo / name).write_text('test fixture', encoding='utf-8')
            (repo / 'src/vcpkg.json').write_text('{"builtin-baseline":"fixture"}', encoding='utf-8')
            output = root / 'output'
            notices.collect(installed, 'x64-windows', output, repo)
            self.assertEqual((output / 'licenses/vtk/licenses/component/terms.txt').read_text(), 'Nested terms')
            record = json.loads((output / 'dependencies.json').read_text())['dependencies'][0]
            self.assertEqual(record['port_version'], '18')
            self.assertFalse(record['runtime_use_proven'])
            self.assertEqual(len(record['license_evidence']), 2)

    def test_internal_helper_uses_vcpkg_licence_but_runtime_still_requires_notice(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            installed = root / 'installed'
            (installed / 'vcpkg').mkdir(parents=True)
            repo = root / 'repo'
            (repo / 'src/tetgen').mkdir(parents=True)
            for name in ('licence.txt', 'gpl.txt', 'fdl-1.3.txt', 'src/tetgen/LICENSE'):
                (repo / name).write_text('test fixture', encoding='utf-8')
            (repo / 'src/vcpkg.json').write_text('{"builtin-baseline":"fixture"}', encoding='utf-8')
            vcpkg = root / 'vcpkg-root'
            vcpkg.mkdir()
            (vcpkg / 'LICENSE.txt').write_text('MIT licence fixture', encoding='utf-8')
            (vcpkg / 'LICENSE.txt').chmod(0o444)
            for component in ('boost-uninstall', 'runtime-without-notice'):
                with self.subTest(component=component):
                    (installed / 'vcpkg/status').write_text(
                        f'Package: {component}\nVersion: 1.92.0\nArchitecture: x64-windows\nStatus: install ok installed\n',
                        encoding='utf-8')
                    share = installed / 'x64-windows/share' / component
                    share.mkdir(parents=True)
                    (share / 'vcpkg.spdx.json').write_text(json.dumps({'packages': [
                        {'name': component, 'licenseConcluded': 'MIT'}]}), encoding='utf-8')
                    output = root / component
                    if component == 'boost-uninstall':
                        notices.collect(installed, 'x64-windows', output, repo, vcpkg_root=vcpkg)
                        # Recollection must replace the read-only copied licence.
                        notices.collect(installed, 'x64-windows', output, repo, vcpkg_root=vcpkg)
                        record = json.loads((output / 'dependencies.json').read_text())['dependencies'][0]
                        self.assertEqual(record['relationship'], 'build-only')
                        self.assertEqual((output / 'licenses' / component / 'vcpkg-LICENSE.txt').read_text(),
                                         'MIT licence fixture')
                    else:
                        with self.assertRaisesRegex(RuntimeError, 'Missing licence evidence'):
                            notices.collect(installed, 'x64-windows', output, repo, vcpkg_root=vcpkg)

    def test_absent_status_does_not_produce_empty_success(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(FileNotFoundError):
                notices.collect(Path(folder), 'x64-windows', Path(folder) / 'output', Path(folder))

    def test_linux_wrapper_requires_owned_inventory_without_library_payload(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            installed = root / 'installed'
            repo = root / 'repo'
            (repo / 'src/tetgen').mkdir(parents=True)
            for name in ('licence.txt', 'gpl.txt', 'fdl-1.3.txt', 'src/tetgen/LICENSE'):
                (repo / name).write_text('fixture', encoding='utf-8')
            (repo / 'src/vcpkg.json').write_text('{"builtin-baseline":"fixture"}', encoding='utf-8')
            (installed / 'vcpkg/info').mkdir(parents=True)
            for component in ('opengl', 'libiconv', 'pthreads', 'pthread', 'dirent'):
                for triplet, payload, has_inventory in (
                        ('x64-linux-dynamic', False, True),
                        ('x64-linux-dynamic', True, True),
                        ('x64-linux-dynamic', False, False),
                        ('x64-windows', False, True)):
                    with self.subTest(component=component, triplet=triplet, payload=payload,
                                      has_inventory=has_inventory):
                        (installed / 'vcpkg/status').write_text(
                            f'Package: {component}\nVersion: 1.0\nArchitecture: {triplet}\nStatus: install ok installed\n',
                            encoding='utf-8')
                        share = installed / triplet / 'share' / component
                        share.mkdir(parents=True, exist_ok=True)
                        (share / 'vcpkg.spdx.json').write_text('{"packages":[]}', encoding='utf-8')
                        # Another port may install files in this same directory.
                        (share / 'registry.xml').write_text('foreign port data', encoding='utf-8')
                        inventory = installed / 'vcpkg/info' / f'{component}_1.0_{triplet}.list'
                        if has_inventory:
                            entries = [f'{triplet}/share/{component}/',
                                       f'{triplet}/share/{component}/vcpkg.spdx.json']
                            if payload:
                                entries.append(f'{triplet}/include/library.h')
                            inventory.write_text('\n'.join(entries) + '\n', encoding='utf-8')
                        else:
                            inventory.unlink(missing_ok=True)
                        output = root / 'output'
                        if triplet == 'x64-linux-dynamic' and not payload and has_inventory:
                            notices.collect(installed, triplet, output, repo)
                            record = json.loads((output / 'dependencies.json').read_text())['dependencies'][0]
                            self.assertFalse(record['license_evidence'])
                            classification = record['no_library_payload']
                            self.assertEqual((output / classification['inventory']).read_bytes(), inventory.read_bytes())
                            self.assertFalse(classification['system_library_notices_collected'])
                            self.assertTrue(record['review_required'])
                        else:
                            with self.assertRaisesRegex(RuntimeError, 'Missing licence evidence'):
                                notices.collect(installed, triplet, output, repo)


if __name__ == '__main__':
    unittest.main()
