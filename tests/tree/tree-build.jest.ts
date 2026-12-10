import { DistanceMatrix, neighborJoining, upgma } from '../../src/tree/tree-build';
import { TreeNode } from '../../src/tree/types';

/** A symmetric matrix from its upper triangle, row by row. */
function matrix(size: number, upper: number[]): DistanceMatrix {
  const values = new Float64Array(size * size);
  let next = 0;
  for (let i = 0; i < size; i++) {
    for (let j = i + 1; j < size; j++) values[i * size + j] = values[j * size + i] = upper[next++];
  }
  return { size, values };
}

/** Distance between every two leaves along the branches of the tree, by leaf id. */
function pathDistances(root: TreeNode, size: number): number[][] {
  // Each leaf's path to the root, as (node id, length above it).
  const paths = new Map<number, { id: number; length: number }[]>();
  const walk = (node: TreeNode, above: { id: number; length: number }[]): void => {
    const here = [...above, { id: node.id, length: node.length ?? 0 }];
    if (node.children.length === 0) paths.set(node.id, here);
    for (const child of node.children) walk(child, here);
  };
  walk(root, []);
  const result: number[][] = [];
  for (let i = 0; i < size; i++) {
    result.push([]);
    for (let j = 0; j < size; j++) {
      const a = paths.get(i) ?? [];
      const b = paths.get(j) ?? [];
      let shared = 0;
      while (shared < a.length && shared < b.length && a[shared].id === b[shared].id) shared++;
      const sum = (path: { length: number }[]): number => path.slice(shared).reduce((s, step) => s + step.length, 0);
      result[i].push(sum(a) + sum(b));
    }
  }
  return result;
}

/** The splits of the leaves that the inner branches make, each written from the side without leaf 0. */
function splits(root: TreeNode, size: number): string[] {
  const found = new Set<string>();
  const leavesBelow = (node: TreeNode): number[] => {
    if (node.children.length === 0) return [node.id];
    const below = node.children.flatMap(leavesBelow).sort((a, b) => a - b);
    if (node !== root && below.length > 1 && below.length < size - 1) {
      const side = below.includes(0) ? [...Array(size).keys()].filter(leaf => !below.includes(leaf)) : below;
      found.add(side.join(','));
    }
    return below;
  };
  leavesBelow(root);
  return [...found].sort();
}

function expectClose(actual: number[][], expected: number[][]): void {
  for (let i = 0; i < expected.length; i++) {
    for (let j = 0; j < expected.length; j++) expect(actual[i][j]).toBeCloseTo(expected[i][j], 9);
  }
}

function square(distances: DistanceMatrix): number[][] {
  return Array.from({ length: distances.size }, (_, i) =>
    Array.from({ length: distances.size }, (_, j) => distances.values[i * distances.size + j]),
  );
}

describe('neighborJoining', () => {
  // The five taxa worked through step by step in the Wikipedia article on neighbor joining.
  const textbook = matrix(5, [5, 9, 9, 8, 10, 10, 9, 8, 7, 3]);

  it('rebuilds the textbook tree: its two inner branches and every length', () => {
    const { root, rooted } = neighborJoining(textbook);
    expect(rooted).toBe(false);
    expect(root.children).toHaveLength(3);
    // a and b against the rest; d and e against the rest.
    expect(splits(root, 5)).toEqual(['2,3,4', '3,4']);
    // The matrix is additive: the tree gives back every distance it was built from.
    expectClose(pathDistances(root, 5), square(textbook));
    // And the lengths the article arrives at: a 2, b 3, c 4, d 2, e 1.
    const limb = new Map<number, number>();
    const visit = (node: TreeNode): void => {
      if (node.children.length === 0) limb.set(node.id, node.length ?? NaN);
      node.children.forEach(visit);
    };
    visit(root);
    expect([0, 1, 2, 3, 4].map(leaf => limb.get(leaf))).toEqual([2, 3, 4, 2, 1]);
  });

  it('numbers the leaves by their rows, and the inner nodes after them', () => {
    const { root } = neighborJoining(textbook);
    const ids: number[] = [];
    const leaves: number[] = [];
    const visit = (node: TreeNode): void => {
      ids.push(node.id);
      if (node.children.length === 0) leaves.push(node.id);
      expect(node.name).toBeUndefined();
      node.children.forEach(visit);
    };
    visit(root);
    expect(leaves.sort()).toEqual([0, 1, 2, 3, 4]);
    expect(ids.sort((a, b) => a - b)).toEqual([0, 1, 2, 3, 4, 5, 6, 7]);
  });

  it('recovers a tree with positive inner branches from its own distances, whatever the order of the rows', () => {
    // ((0:1,1:2):3,(2:4,(3:5,4:6):1.5):2.5,5:7) — as distances between its six leaves.
    const additive = matrix(6, [3, 10.5, 13, 14, 11, 11.5, 14, 15, 12, 10.5, 11.5, 13.5, 11, 16, 17]);
    const { root } = neighborJoining(additive);
    expect(splits(root, 6)).toEqual(['2,3,4', '2,3,4,5', '3,4']);
    expectClose(pathDistances(root, 6), square(additive));

    // The same six leaves in another order: the same splits, under the new numbers.
    const order = [4, 2, 5, 0, 3, 1];
    const shuffled = new Float64Array(36);
    for (let i = 0; i < 6; i++) {
      for (let j = 0; j < 6; j++) shuffled[i * 6 + j] = additive.values[order[i] * 6 + order[j]];
    }
    const again = neighborJoining({ size: 6, values: shuffled });
    expectClose(pathDistances(again.root, 6), square({ size: 6, values: shuffled }));
    const original = (side: string): string =>
      side
        .split(',')
        .map(leaf => order[Number(leaf)])
        .sort((a, b) => a - b)
        .join(',');
    // {0,1} | rest, {3,4} | rest, {2,3,4} | rest — each named from either side.
    const complement = (side: string): string =>
      [0, 1, 2, 3, 4, 5].filter(leaf => !side.split(',').map(Number).includes(leaf)).join(',');
    const normal = (side: string): string => (side.split(',').includes('0') ? complement(side) : side);
    expect(splits(again.root, 6).map(original).map(normal).sort()).toEqual(['2,3,4', '2,3,4,5', '3,4']);
  });

  it('keeps a negative branch where the distances do not fit a tree', () => {
    // 0 and 1 are identical, 1 and 2 are identical, and 0 and 2 are as far apart as can be.
    const { root } = neighborJoining(matrix(3, [0, 1, 0]));
    const lengths = root.children.map(child => child.length);
    expect(root.children.map(child => child.id)).toEqual([0, 1, 2]);
    expect(lengths).toEqual([0.5, -0.5, 0.5]);
    // The three limbs still add up to the three distances.
    expectClose(pathDistances(root, 3), [
      [0, 0, 1],
      [0, 0, 0],
      [1, 0, 0],
    ]);
  });

  it('joins the first pair, in row order, when every pair is as good as another', () => {
    // A star: every two leaves are 2 apart.
    const { root } = neighborJoining(matrix(5, Array<number>(10).fill(2)));
    // 0 and 1 first, then that cluster with 2; the rest meet at the root.
    expect(splits(root, 5)).toEqual(['2,3,4', '3,4']);
    expectClose(pathDistances(root, 5), square(matrix(5, Array<number>(10).fill(2))));
  });

  it('handles one row and two', () => {
    expect(neighborJoining({ size: 1, values: [0] }).root).toEqual({ id: 0, children: [] });
    const pair = neighborJoining(matrix(2, [3]));
    expect(pair.root).toEqual({
      id: 2,
      children: [
        { id: 0, length: 1.5, children: [] },
        { id: 1, length: 1.5, children: [] },
      ],
    });
  });

  it('does not change the matrix it is given', () => {
    const before = Array.from(textbook.values);
    neighborJoining(textbook);
    upgma(textbook);
    expect(Array.from(textbook.values)).toEqual(before);
  });

  it('refuses what is not a matrix of distances', () => {
    expect(() => neighborJoining({ size: 0, values: [] })).toThrow();
    expect(() => neighborJoining({ size: 2, values: [0, 1, 1] })).toThrow();
    expect(() => neighborJoining({ size: 2, values: [0, 1, 2, 0] })).toThrow();
    expect(() => neighborJoining({ size: 2, values: [1, 1, 1, 0] })).toThrow();
    expect(() => neighborJoining({ size: 2, values: [0, -1, -1, 0] })).toThrow();
    expect(() => neighborJoining({ size: 2, values: [0, NaN, NaN, 0] })).toThrow();
    expect(() => neighborJoining({ size: 2, values: [0, Infinity, Infinity, 0] })).toThrow();
    // Finite, and too large for the sums the method makes to stay finite.
    const huge = matrix(3, [1e308, 1e308, 1e308]);
    expect(() => neighborJoining(huge)).toThrow();
    expect(() => upgma(huge)).toThrow();
  });

  it('builds from the numbers it checked, whatever the array answers when read again', () => {
    let reads = 0;
    const shifty = new Proxy([0, 1, 1, 0], {
      get: (target, key): unknown => {
        if (key === '1' || key === '2') return reads++ < 2 ? 1 : NaN;
        return Reflect.get(target, key) as unknown;
      },
    });
    const { root } = neighborJoining({ size: 2, values: shifty });
    expect(root.children.map(child => child.length)).toEqual([0.5, 0.5]);
  });
});

describe('upgma', () => {
  // The five sequences worked through in the Wikipedia article on UPGMA.
  const textbook = matrix(5, [17, 21, 31, 23, 30, 34, 21, 28, 39, 43]);

  it('rebuilds the textbook tree: the order of joining and the height of every node', () => {
    const { root, rooted } = upgma(textbook);
    expect(rooted).toBe(true);
    expect(root.children).toHaveLength(2);
    // (a,b) at 8.5, then e at 11; (c,d) at 14; the root at 16.5.
    const heights = new Map<string, number>();
    const height = (node: TreeNode): number => {
      if (node.children.length === 0) return 0;
      const below = node.children.map(child => height(child) + (child.length ?? NaN));
      // Ultrametric: every child puts its parent at the same height.
      for (const value of below) expect(value).toBeCloseTo(below[0], 9);
      const leaves: number[] = [];
      const collect = (inner: TreeNode): void => {
        if (inner.children.length === 0) leaves.push(inner.id);
        inner.children.forEach(collect);
      };
      collect(node);
      heights.set(leaves.sort().join(','), below[0]);
      return below[0];
    };
    height(root);
    expect(Object.fromEntries(heights)).toEqual({ '0,1': 8.5, '0,1,4': 11, '2,3': 14, '0,1,2,3,4': 16.5 });
  });

  it('counts every row once when averaging: a cluster of three outweighs a single row', () => {
    // 0, 1 and 2 are close; 3 is 10 from 0 and 1 and 40 from 2; 4 is 30 from the first three.
    // Weighted by size, {0,1,2} is 20 from 3 — closer than 3 is to 4 (24), so 3 joins the three.
    // Averaging the two clusters {0,1} and {2} as equals would put it at 25, and 3 would join 4.
    const { root } = upgma(matrix(5, [2, 4, 10, 30, 4, 10, 30, 40, 30, 24]));
    const clusters: string[] = [];
    const collect = (node: TreeNode): number[] => {
      if (node.children.length === 0) return [node.id];
      const below = node.children.flatMap(collect).sort((a, b) => a - b);
      clusters.push(below.join(','));
      return below;
    };
    collect(root);
    expect(clusters.sort()).toEqual(['0,1', '0,1,2', '0,1,2,3', '0,1,2,3,4']);
    // {0,1,2,3} stands at half the size-weighted distance: (10 + 10 + 40) / 3 / 2.
    const four = root.children.find(child => child.children.length > 0);
    const three = four?.children.find(child => child.children.length > 0);
    expect((three?.length ?? NaN) + 2).toBeCloseTo(10, 9);
  });

  it('handles one row and two', () => {
    expect(upgma({ size: 1, values: [0] })).toEqual({ root: { id: 0, children: [] }, rooted: true });
    expect(upgma(matrix(2, [3])).root.children.map(child => child.length)).toEqual([1.5, 1.5]);
  });
});
