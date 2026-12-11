import { strict as assert } from 'node:assert';
import { test } from 'node:test';
import { hidePolymerGaps } from '../../memprotmd/molstar-gaps.mjs';

function representation(type, visuals) {
  return {
    cell: {
      transform: { params: { type: { name: type, params: { quality: 'high' } }, colorTheme: { name: 'chain-id' } } },
      obj: { data: { repr: { props: { visuals } } } },
    },
  };
}

test('hides gaps in every cartoon without changing other visuals or representations', async () => {
  const cartoon = representation('cartoon', ['polymer-trace', 'polymer-gap', 'nucleotide-ring']);
  const otherCartoon = representation('cartoon', ['polymer-trace', 'polymer-gap']);
  const unchanged = representation('cartoon', ['polymer-trace']);
  const spacefill = representation('spacefill', ['polymer-gap']);
  const first = { representations: [cartoon, unchanged, spacefill] };
  const second = { representations: [otherCartoon] };
  const calls = [];
  const viewer = { plugin: { managers: { structure: {
    hierarchy: { current: { structures: [{ components: [first] }, { components: [second] }] } },
    component: { async updateRepresentations(...args) { calls.push(args); } },
  } } } };

  await hidePolymerGaps(viewer);

  assert.equal(calls.length, 2);
  assert.deepEqual(calls[0], [[first], cartoon, {
    type: { name: 'cartoon', params: { quality: 'high', visuals: ['polymer-trace', 'nucleotide-ring'] } },
    colorTheme: { name: 'chain-id' },
  }]);
  assert.deepEqual(calls[1][2].type.params.visuals, ['polymer-trace']);
  assert.deepEqual(cartoon.cell.obj.data.repr.props.visuals, ['polymer-trace', 'polymer-gap', 'nucleotide-ring']);
});

test('reports representation update errors', async () => {
  const component = { representations: [representation('cartoon', ['polymer-trace', 'polymer-gap'])] };
  const viewer = { plugin: { managers: { structure: {
    hierarchy: { current: { structures: [{ components: [component] }] } },
    component: { async updateRepresentations() { throw new Error('update failed'); } },
  } } } };
  await assert.rejects(hidePolymerGaps(viewer), /update failed/);
});
