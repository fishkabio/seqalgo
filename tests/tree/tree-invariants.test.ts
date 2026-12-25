import {
  ladderizeTree,
  matchTreeLeaves,
  midpointRootTree,
  numberTree,
  pruneTree,
  rerootTree,
  rerootTreeAtNode,
  rotateTreeNode,
  treeLeaves,
  TreeNode,
  TreeNodeInput,
  treeNodes,
} from '../../src/tree';
import { freezeTree } from './tree-test-utils';

/**
 * Oracles over random trees. Everything here is computed from the trees themselves by plain recursive
 * code that shares nothing with the operations: leaf-to-leaf distances, and the splits of the leaf set
 * with what each split's branch carries.
 */

/** A small deterministic generator: the same trees on every run. */
function makeRandom(seed: number): () => number {
  let state = seed >>> 0;
  return () => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return state / 0x100000000;
  };
}

type LengthMode = 'all' | 'none' | 'some' | 'signed';

interface RandomTreeOptions {
  leaves: number;
  lengths: LengthMode;
  /** Whether to label internal nodes with support, one label per split. */
  support: boolean;
}

/**
 * Builds a random tree: nodes with two to four children, now and then one with a single child.
 * Lengths are multiples of 1/8, so that sums and halves of them are exact and can be compared with ===.
 */
function randomTree(random: () => number, options: RandomTreeOptions): TreeNode {
  const length = (): number | undefined => {
    if (options.lengths === 'none') return undefined;
    if (options.lengths === 'some' && random() < 0.3) return undefined;
    // Neighbor joining leaves a few branches negative.
    if (options.lengths === 'signed' && random() < 0.25) return -Math.floor(random() * 8) / 8;
    return Math.floor(random() * 40) / 8;
  };
  type Draft = { name?: string; length?: number; comments?: string[]; branchComments?: string[]; children: Draft[] };
  let tags = 0;
  // Every tag is on one branch only, so where it ends up says where that branch went.
  const tagged = (node: Draft): Draft => (random() < 0.4 ? { ...node, branchComments: [`b${tags++}`] } : node);
  const build = (names: string[]): Draft => {
    if (names.length === 1) return tagged({ name: names[0], length: length(), children: [] });
    const groupCount = Math.min(names.length, 2 + Math.floor(random() * 3 * random()));
    const groups: string[][] = Array.from({ length: groupCount }, () => []);
    names.forEach((name, i) => groups[i < groupCount ? i : Math.floor(random() * groupCount)].push(name));
    const node: Draft = tagged({ length: length(), children: groups.map(build) });
    if (random() < 0.3) node.comments = [`c${names[0]}`];
    return random() < 0.15 ? tagged({ length: length(), children: [node] }) : node;
  };
  const draft = build(Array.from({ length: options.leaves }, (_, i) => `t${i}`));
  delete draft.length;
  delete draft.branchComments;
  const root = numberTree(draft);
  if (!options.support) return freezeTree(root);
  // A support label is a function of the split, and each split gets it once: the two branches under
  // a two-child root, or the branches of a single-child chain, make the same split.
  const table = splitTable(root);
  const labelled = new Set<string>();
  const relabel = (node: TreeNode, isRoot: boolean): TreeNodeInput => {
    const children = node.children.map(child => relabel(child, false));
    const key = isRoot ? undefined : table.keyOf.get(node.id);
    if (node.children.length === 0 || key === undefined || labelled.has(key) || random() < 0.2)
      return { ...node, children };
    labelled.add(key);
    return { ...node, name: supportOfSplit(key), children };
  };
  return freezeTree(numberTree(relabel(root, true)));
}

/** A number that stands for a split, so that a label found on the wrong split is caught. */
function supportOfSplit(key: string): string {
  let hash = 7;
  for (let i = 0; i < key.length; i++) hash = (hash * 31 + key.charCodeAt(i)) % 9973;
  return String(hash);
}

/** Leaf ids below each node, by recursion. */
function leafIdsBelow(node: TreeNode, into: Map<number, number[]>): number[] {
  const ids = node.children.length === 0 ? [node.id] : node.children.flatMap(child => leafIdsBelow(child, into));
  into.set(node.id, ids);
  return ids;
}

interface SplitTable {
  /** Split key of every node that makes one, by node id. */
  keyOf: Map<number, string>;
  /** Total length of the branches that make each split; a missing length counts as zero. */
  lengths: Map<string, number>;
  /** Support labels found on the internal branches of each split. */
  supports: Map<string, string[]>;
  /** Branch comments found on the branches of each split. */
  branchComments: Map<string, string[]>;
}

/**
 * Describes the tree as an unrooted one: every branch cuts the leaves in two, and the cut is named by
 * the side that does not hold the smallest leaf id. Branches that make the same cut are added up.
 */
function splitTable(root: TreeNode): SplitTable {
  const below = new Map<number, number[]>();
  const all = leafIdsBelow(root, below);
  const smallest = Math.min(...all);
  const table: SplitTable = { keyOf: new Map(), lengths: new Map(), supports: new Map(), branchComments: new Map() };
  const visit = (node: TreeNode, isRoot: boolean): void => {
    const side = below.get(node.id) ?? [];
    // A node above all the leaves cuts nothing off: it is a stem.
    if (!isRoot && side.length < all.length) {
      const inside = new Set(side);
      const named = inside.has(smallest) ? all.filter(id => !inside.has(id)) : side;
      const key = [...named].sort((a, b) => a - b).join(',');
      table.keyOf.set(node.id, key);
      table.lengths.set(key, (table.lengths.get(key) ?? 0) + (node.length ?? 0));
      if (node.children.length > 0 && node.name !== undefined) {
        table.supports.set(key, [...(table.supports.get(key) ?? []), node.name].sort());
      }
      if (node.branchComments) {
        table.branchComments.set(key, [...(table.branchComments.get(key) ?? []), ...node.branchComments].sort());
      }
    }
    node.children.forEach(child => visit(child, false));
  };
  visit(root, true);
  return table;
}

/** Distance between every two leaves, keyed "smallerId-largerId"; a missing length counts as zero. */
function leafDistances(root: TreeNode): Map<string, number> {
  const distances = new Map<string, number>();
  const visit = (node: TreeNode): Map<number, number> => {
    if (node.children.length === 0) return new Map([[node.id, 0]]);
    const depths = new Map<number, number>();
    for (const child of node.children) {
      const below = visit(child);
      for (const [leaf, depth] of below) {
        const fromHere = depth + (child.length ?? 0);
        for (const [other, otherDepth] of depths) {
          distances.set(`${Math.min(leaf, other)}-${Math.max(leaf, other)}`, fromHere + otherDepth);
        }
      }
      for (const [leaf, depth] of below) depths.set(leaf, depth + (child.length ?? 0));
    }
    return depths;
  };
  visit(root);
  return distances;
}

/** What every node carries as its own, by id: its comments, and its name unless that is a support value. */
function nodeData(root: TreeNode): Map<number, string> {
  return new Map(
    treeNodes(root).map(node => {
      const isSupport = node.children.length > 0 && /^\d+$/.test(node.name ?? '');
      return [node.id, JSON.stringify([isSupport ? null : (node.name ?? null), node.comments ?? null])];
    }),
  );
}

/** The split each branch tag sits on. Fails on a tag that is on two branches. */
function tagSplits(table: SplitTable): Map<string, string> {
  const splits = new Map<string, string>();
  for (const [key, tags] of table.branchComments) {
    for (const tag of tags) {
      if (splits.has(tag)) throw new Error(`Branch tag ${tag} is on two branches.`);
      splits.set(tag, key);
    }
  }
  return splits;
}

const leafSummary = (root: TreeNode): string[] =>
  treeLeaves(root)
    .map(leaf => `${leaf.id}:${leaf.name}`)
    .sort();

/** Depth of every leaf below a node; a missing length counts as zero. */
function leafDepths(node: TreeNode): number[] {
  if (node.children.length === 0) return [0];
  return node.children.flatMap(child => leafDepths(child).map(depth => depth + (child.length ?? 0)));
}

const MODES: LengthMode[] = ['all', 'none', 'some', 'signed'];

/** Runs a check over a few hundred random trees of every kind. */
function forRandomTrees(
  support: boolean,
  check: (root: TreeNode, random: () => number, mode: LengthMode) => void,
): void {
  const random = makeRandom(20261205);
  for (let round = 0; round < 320; round++) {
    const mode = MODES[round % MODES.length];
    check(randomTree(random, { leaves: 2 + Math.floor(random() * 14), lengths: mode, support }), random, mode);
  }
}

const pick = <T>(items: readonly T[], random: () => number): T => items[Math.floor(random() * items.length)];

describe('tree operations on random trees', () => {
  it('rotating and ladderizing change the order of the leaves and nothing else', () => {
    forRandomTrees(true, (root, random) => {
      const results = [
        ladderizeTree(root),
        ladderizeTree(root, 'descending'),
        rotateTreeNode(root, pick(treeNodes(root), random).id),
      ];
      for (const result of results) {
        expect(leafSummary(result)).toEqual(leafSummary(root));
        expect(leafDistances(result)).toEqual(leafDistances(root));
        expect(splitTable(result)).toEqual(splitTable(root));
        expect(nodeData(result)).toEqual(nodeData(root));
        expect(result.id).toBe(root.id);
      }
      // Ladderized: under every node the clades grow from first to last.
      for (const node of treeNodes(results[0])) {
        const sizes = node.children.map(child => treeLeaves(child).length);
        expect(sizes).toEqual([...sizes].sort((a, b) => a - b));
      }
      expect(ladderizeTree(results[0])).toBe(results[0]);
    });
  });

  it('rerooting keeps the leaves, their distances, and every split with its length and support', () => {
    forRandomTrees(true, (root, random) => {
      const target = pick(treeNodes(root), random);
      const position = pick([0, 0.25, 0.5, 0.75, 1], random);
      const result = rerootTree(root, target.id, { position });
      const before = splitTable(root);
      const after = splitTable(result);
      expect(leafSummary(result)).toEqual(leafSummary(root));
      expect(leafDistances(result)).toEqual(leafDistances(root));
      expect(after.lengths).toEqual(before.lengths);
      // Each support value is still on its own split, once. Splits that cut off one leaf have no
      // support to speak of: a label there is dropped rather than turned into a leaf name.
      const scored = (table: SplitTable): [string, string[]][] =>
        [...table.supports].filter(([key]) => key.includes(',')).sort(([a], [b]) => a.localeCompare(b));
      const complementIsOneLeaf = (key: string): boolean => key.split(',').length === treeLeaves(root).length - 1;
      expect(scored(after).filter(([key]) => !complementIsOneLeaf(key))).toEqual(
        scored(before).filter(([key]) => !complementIsOneLeaf(key)),
      );
      for (const [key, labels] of after.supports) {
        expect(labels).toEqual([supportOfSplit(key)]);
      }
      // Every branch comment that is still there is on the split it was on, and on one branch only.
      // (Some are dropped by design: where two branches join, and on a stem that goes.)
      const tagsBefore = tagSplits(before);
      for (const [tag, key] of tagSplits(after)) expect(key).toBe(tagsBefore.get(tag));
    });
  });

  it('rerooting puts the root on the branch it was asked for, at the share it was asked for', () => {
    forRandomTrees(false, (root, random) => {
      const nodes = treeNodes(root);
      const target = pick(nodes, random);
      const position = pick([0, 0.25, 0.5, 0.75, 1], random);
      const result = rerootTree(root, target.id, { position });
      const below = new Set(treeLeaves(target).map(leaf => leaf.id));
      // What is expected is worked out from the ORIGINAL tree: which branch, how long, how far along.
      if (below.size === treeLeaves(root).length) {
        // The root itself, or a node with nothing but a stem above it: no other side to root against.
        expect(result).toBe(root);
        return;
      }
      const parent = nodes.find(node => node.children.includes(target));
      const slides = parent === root && root.children.length === 2;
      const sibling = root.children.find(child => child !== target);
      const branch = slides
        ? target.length === undefined && sibling?.length === undefined
          ? undefined
          : (target.length ?? 0) + (sibling?.length ?? 0)
        : target.length;
      if (slides && branch === undefined) {
        expect(result).toBe(root);
        return;
      }
      // One child of the new root holds exactly the leaves that were below the target.
      expect(result.children.length).toBe(2);
      const sides = result.children.map(child => treeLeaves(child).map(leaf => leaf.id));
      const side = sides.findIndex(ids => ids.length === below.size && ids.every(id => below.has(id)));
      expect(side).toBeGreaterThanOrEqual(0);
      expect(result.children[side].length).toBe(branch === undefined ? undefined : position * branch);
      expect(result.id).toBe(slides ? root.id : Math.max(...nodes.map(node => node.id)) + 1);
    });
  });

  it('rerooting leaves on every surviving node what the node itself carries', () => {
    forRandomTrees(true, (root, random) => {
      const result = rerootTree(root, pick(treeNodes(root), random).id);
      const before = nodeData(root);
      const fresh: number[] = [];
      for (const [id, data] of nodeData(result)) {
        if (before.has(id)) expect(data).toBe(before.get(id));
        else fresh.push(id);
      }
      // At most one node is new — the root — and it has the id after the largest.
      expect(fresh.length).toBeLessThanOrEqual(1);
      if (fresh.length === 1) {
        expect(fresh[0]).toBe(result.id);
        expect(fresh[0]).toBe(Math.max(...before.keys()) + 1);
      }
      // A node is only ever removed when it carries nothing of its own.
      const ids = new Set(treeNodes(result).map(node => node.id));
      for (const node of treeNodes(root)) {
        if (ids.has(node.id)) continue;
        const carriesNothing = before.get(node.id) === JSON.stringify([null, null]);
        const isStem = treeLeaves(node).length === treeLeaves(root).length;
        expect(carriesNothing || isStem).toBe(true);
      }
    });
  });

  it('making a node the root keeps the leaves, their distances and the splits', () => {
    forRandomTrees(true, (root, random) => {
      const internal = treeNodes(root).filter(node => node.children.length > 0);
      const target = pick(internal, random);
      const result = rerootTreeAtNode(root, target.id);
      expect(result.id).toBe(target.id);
      expect(leafSummary(result)).toEqual(leafSummary(root));
      expect(leafDistances(result)).toEqual(leafDistances(root));
      expect(splitTable(result).lengths).toEqual(splitTable(root).lengths);
      for (const [key, labels] of splitTable(result).supports) {
        expect(labels).toEqual([supportOfSplit(key)]);
      }
    });
  });

  it('midpoint rooting puts the root halfway along a longest path, and does nothing the second time', () => {
    forRandomTrees(false, (root, _random, mode) => {
      const result = midpointRootTree(root);
      expect(leafSummary(result)).toEqual(leafSummary(root));
      expect(midpointRootTree(result)).toBe(result);
      if (mode !== 'all' && mode !== 'signed') return;
      const distances = leafDistances(root);
      const longest = Math.max(...distances.values());
      for (const [pair, distance] of leafDistances(result)) {
        expect(distance).toBeCloseTo(distances.get(pair) ?? NaN, 9);
      }
      // No path longer than zero: nothing to halve.
      if (!(longest > 0)) {
        expect(result).toBe(root);
        return;
      }
      // The deepest leaves under two different children of the root are both half the longest path away.
      const reaches = result.children
        .map(child => Math.max(...leafDepths(child)) + (child.length ?? 0))
        .sort((a, b) => b - a);
      expect(reaches[0]).toBeCloseTo(longest / 2, 9);
      expect(reaches[1]).toBeCloseTo(longest / 2, 9);
    });
  });

  it('pruning keeps the chosen leaves and the distances among them, and leaves no new bends', () => {
    forRandomTrees(true, (root, random) => {
      const kept = new Set(
        treeLeaves(root)
          .filter(() => random() < 0.6)
          .map(leaf => leaf.id),
      );
      const result = pruneTree(root, leaf => kept.has(leaf.id));
      if (kept.size === 0) {
        expect(result).toBeUndefined();
        return;
      }
      if (result === undefined) throw new Error('Expected a tree.');
      expect(
        treeLeaves(result)
          .map(leaf => leaf.id)
          .sort(),
      ).toEqual([...kept].sort());
      const before = leafDistances(root);
      for (const [pair, distance] of leafDistances(result)) expect(distance).toBe(before.get(pair));
      // Order of the leaves that stayed is the order they had.
      expect(treeLeaves(result).map(leaf => leaf.id)).toEqual(
        treeLeaves(root)
          .map(leaf => leaf.id)
          .filter(id => kept.has(id)),
      );
      // A node with one child in the result had one child before as well.
      const unaryBefore = new Set(
        treeNodes(root)
          .filter(node => node.children.length === 1)
          .map(node => node.id),
      );
      for (const node of treeNodes(result)) {
        if (node.children.length === 1) expect(unaryBefore.has(node.id)).toBe(true);
      }
      if (result.id !== root.id) expect([result.length, result.branchComments]).toEqual([undefined, undefined]);
      if (kept.size === treeLeaves(root).length) expect(result).toBe(root);
    });
  });

  it('matching pairs every leaf with the row of its name', () => {
    forRandomTrees(false, (root, random) => {
      const leaves = treeLeaves(root);
      const rows = leaves.map(leaf => leaf.name ?? '').sort(() => random() - 0.5);
      const { rowByLeafId, unmatchedLeafIds, unmatchedRows } = matchTreeLeaves(root, rows);
      expect([unmatchedLeafIds, unmatchedRows]).toEqual([[], []]);
      for (const leaf of leaves) expect(rows[rowByLeafId.get(leaf.id) ?? -1]).toBe(leaf.name);
    });
  });
});

describe('tree operations on a tree deeper than the call stack', () => {
  const depth = 100000;
  // A caterpillar: each level pairs one leaf with the rest of the tree.
  let input: { name?: string; length?: number; children: TreeNodeInput[] } = { name: 'L0', length: 1, children: [] };
  for (let i = 1; i <= depth; i++) {
    input = { length: 1, children: [{ name: `L${i}`, length: 1, children: [] }, input] };
  }
  const root = numberTree(input);
  const deepest = 2 * depth;

  it('numbers and walks it', () => {
    expect(treeNodes(root).length).toBe(2 * depth + 1);
    expect(treeLeaves(root).length).toBe(depth + 1);
    expect(treeNodes(root)[deepest]).toEqual({ id: deepest, name: 'L0', length: 1, children: [] });
  });

  it('reorders it', () => {
    // Already ascending: one leaf, then everything else.
    expect(ladderizeTree(root)).toBe(root);
    // Descending: the rest first at every level; the innermost pair is a tie and keeps its order.
    const flipped = treeLeaves(ladderizeTree(root, 'descending')).map(leaf => leaf.name);
    expect([flipped[0], flipped[1], flipped[2], flipped[depth]]).toEqual(['L1', 'L0', 'L2', `L${depth}`]);
    expect(treeLeaves(rotateTreeNode(root, deepest - 2))[depth].name).toBe('L1');
  });

  it('reroots it', () => {
    const atBottom = rerootTree(root, deepest);
    expect(atBottom.children.map(child => [child.name, child.length])).toEqual([
      ['L0', 0.5],
      [undefined, 0.5],
    ]);
    expect(treeLeaves(atBottom).length).toBe(depth + 1);
    expect(rerootTreeAtNode(root, deepest - 2).id).toBe(deepest - 2);
    // The longest path joins L0 with L1: depth + 1 branches, so the middle is in the middle of the chain.
    const middle = midpointRootTree(root);
    expect(treeLeaves(middle).length).toBe(depth + 1);
    expect(midpointRootTree(middle)).toBe(middle);
  });

  it('prunes and matches it', () => {
    const pruned = pruneTree(root, leaf => leaf.name === 'L0' || leaf.name === `L${depth}`);
    expect(pruned?.children.map(child => [child.name, child.length])).toEqual([
      [`L${depth}`, 1],
      ['L0', depth],
    ]);
    const { rowByLeafId, unmatchedLeafIds } = matchTreeLeaves(root, ['L0', `L${depth}`]);
    expect([rowByLeafId.size, unmatchedLeafIds.length]).toEqual([2, depth - 1]);
  });
});
