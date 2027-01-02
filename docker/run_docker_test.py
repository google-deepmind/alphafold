# Copyright 2021 DeepMind Technologies Limited
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Regression tests for the Docker launcher's database path guard."""

from pathlib import Path
import shutil
import subprocess
import sys

from absl.testing import absltest
from absl.testing import parameterized


class DataDirectoryTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    root = Path(self.create_tempdir().full_path)
    self.repo = root / 'checkout'
    self.data = self.repo / 'data'
    self.data.mkdir(parents=True)
    self.external_data = root / 'external_data'
    self.external_data.mkdir()
    self.launcher = self.repo / 'docker' / 'run_docker.py'
    self.launcher.parent.mkdir()
    shutil.copyfile(Path(__file__).with_name('run_docker.py'), self.launcher)

  def _run_launcher(self, data_dir):
    # An absent FASTA's parent is a sentinel: even if the path guard accepts
    # the database directory, the launcher fails before connecting to Docker.
    result = subprocess.run(
        [
            sys.executable,
            str(self.launcher),
            f'--data_dir={data_dir}',
            '--fasta_paths=missing-dir/target.fasta',
            '--max_template_date=2020-01-01',
        ],
        cwd=self.repo,
        capture_output=True,
        text=True,
        check=False,
    )
    self.assertNotEqual(result.returncode, 0)
    return result.stderr

  @parameterized.parameters('absolute', 'relative', 'dotdot', 'symlink', 'root')
  def test_rejects_database_inside_checkout(self, path_type):
    if path_type == 'absolute':
      path = str(self.data)
    elif path_type == 'relative':
      path = 'data'
    elif path_type == 'dotdot':
      path = str(self.external_data / '..' / 'checkout' / 'data')
    elif path_type == 'root':
      path = '.'
    else:
      link = self.repo.parent / 'link_to_data'
      link.symlink_to(self.data, target_is_directory=True)
      path = str(link)
    self.assertIn(
        'should not be a subdirectory in the AlphaFold repository directory',
        self._run_launcher(path),
    )

  @parameterized.parameters('relative', 'symlink')
  def test_allows_database_outside_checkout(self, path_type):
    if path_type == 'relative':
      path = '../external_data'
    else:
      link = self.repo / 'link_to_external_data'
      link.symlink_to(self.external_data, target_is_directory=True)
      path = str(link)
    self.assertIn(
        'Failed to find source directory',
        self._run_launcher(path),
    )


if __name__ == '__main__':
  absltest.main()
