/** v0.4 RF suite: schema-3 save/load and validation of the suite slice. */
import { describe, it, expect } from 'vitest';
import { readFileSync } from 'node:fs';
import { loadProject, serializeProject, defaultState, defaultSuite } from '../src/state/store';

const text = readFileSync(new URL('./fixtures/project-v0.2.2.json', import.meta.url), 'utf8');

describe('schema 3 (RF suite)', () => {
  it('older projects get the default suite', () => {
    const s = loadProject(text);
    expect(s.suite).toEqual(defaultSuite());
  });
  it('suite params, chain, network and tab mode survive save/load', () => {
    const s = defaultState();
    const suite = { params: { utilities: { pmode: 'w', pval: 2 }, pll: { ord: '3' } }, chain: [{ name: 'LNA', type: 'LNA', gain: 18, nf: 0.9, oip3: 30, op1db: 18 }],
      network: { name: 'x.s2p', z0: 50, ports: 2 as const, f: [1e9, 2e9], s: [[0.1, 0, 0, 0, 0.9, 0, 0.2, 0], [0.2, 0, 0, 0, 0.8, 0, 0.3, 0]] as Array<[number, number, number, number, number, number, number, number]> } };
    const back = loadProject(serializeProject({ ...s, suite, mode: 'pll' }));
    expect(back.suite).toEqual(suite);
    expect(back.mode).toBe('pll');
  });
  it('corrupt suite data is dropped, never trusted', () => {
    const o = JSON.parse(serializeProject(defaultState()));
    o.state.mode = 'not-a-tab';
    o.state.suite = { params: { utilities: { pmode: 'bogus', pval: 'x', mval: 3 }, nosuch: { a: 1 }, pll: { pm: 500 } },
      chain: [{ name: 'ok', type: 'Weird', gain: 1, nf: 1, oip3: 1, op1db: 1 }, { gain: 'x' }], network: { f: [1], s: [[1]] } };
    const s = loadProject(JSON.stringify(o));
    expect(s.mode).toBe('smith');
    expect(s.suite.params).toEqual({ utilities: { mval: 3 } });
    expect(s.suite.chain).toEqual([{ name: 'ok', type: 'Other', gain: 1, nf: 1, oip3: 1, op1db: 1 }]);
    expect(s.suite.network).toBeNull();
  });
});
