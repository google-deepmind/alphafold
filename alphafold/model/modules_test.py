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

"""Tests for the monomer template features."""

from unittest import mock

from absl.testing import absltest
from alphafold.common import residue_constants
from alphafold.model import common_modules
from alphafold.model import config
from alphafold.model import modules
import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np


class SingleTemplateEmbeddingTest(absltest.TestCase):

  def test_ignores_missing_pseudo_beta_coordinates(self):
    model = config.model_config('model_1').model
    template = model.embeddings_and_evoformer.template
    template.template_pair_stack.num_block = 0

    # All three backbones are present, but the last CB is missing.
    n, ca, c, cb = (
        residue_constants.atom_order[a] for a in ('N', 'CA', 'C', 'CB')
    )
    positions = np.zeros((3, 37, 3), dtype=np.float32)
    positions[:, n, 1] = 1
    positions[:, c, 0] = 1
    positions[:, cb, 0] = [1, 9, 0]
    masks = np.zeros((3, 37), dtype=np.float32)
    masks[:, [n, ca, c, cb]] = 1
    masks[2, cb] = 0

    @hk.transform
    def embed(xyz):
      aatype = jnp.zeros(3, dtype=jnp.int32)
      beta, beta_mask = modules.pseudo_beta_fn(aatype, xyz, masks)
      batch = {
          'template_aatype': aatype,
          'template_all_atom_positions': xyz,
          'template_all_atom_masks': masks,
          'template_pseudo_beta': beta,
          'template_pseudo_beta_mask': beta_mask,
      }
      return modules.SingleTemplateEmbedding(template, model.global_config)(
          jnp.zeros((3, 3, 1)), batch, jnp.ones((3, 3)), is_training=False
      )

    # Inspect the features without learned projections or normalization.
    with (
        mock.patch.object(common_modules.Linear, '__call__', lambda _, x: x),
        mock.patch.object(common_modules.LayerNorm, '__call__', lambda _, x: x),
    ):
      key = jax.random.PRNGKey(0)
      features = embed.apply({}, key, jnp.asarray(positions))
      changed = embed.apply(
          {}, key, jnp.asarray(positions).at[2, cb, 0].set(24)
      )

    np.testing.assert_array_equal(features, changed)
    bins = features[..., : template.dgram_features.num_bins]
    np.testing.assert_array_equal(
        bins.sum(axis=-1), [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    )
    np.testing.assert_array_equal(features[..., -1], 1)  # Backbone pair mask.


if __name__ == '__main__':
  absltest.main()
