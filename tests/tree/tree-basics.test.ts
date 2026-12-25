import {
  ladderizeTree,
  matchTreeLeaves,
  numberTree,
  pruneTree,
  rotateTreeNode,
  treeLeaves,
  TreeNode,
  treeNodes,
} from '../../src/tree';
import { byName, freezeTree, parseTree, show, showIds, tree } from './tree-test-utils';

const keep =
  (...names: string[]) =>
  (leaf: TreeNode): boolean =>
    leaf.name !== undefined && names.includes(leaf.name);

describe('numberTree', () => {
  it('numbers the nodes in preorder: a parent before its children, children left to right', () => {
    expect(showIds(numberTree(parseTree('((A,B)x,C,(D,(E,F)))')))).toBe('((2,3)1,4,(6,(8,9)7)5)0');
  });

  it('starts from the id it is given', () => {
    expect(showIds(numberTree(parseTree('((A,B),C)'), 10))).toBe('((12,13)11,14)10');
  });

  it('refuses a first id that is not a safe integer, or leaves too few of them', () => {
    expect(() => numberTree(parseTree('(A,B)'), 0.5)).toThrow(new Error('A node id must be a safe integer, got 0.5.'));
    // Three nodes need three ids; the third would be past the last safe integer.
    expect(() => numberTree(parseTree('(A,B)'), Number.MAX_SAFE_INTEGER - 1)).toThrow(
      new Error(`Node ids starting from ${Number.MAX_SAFE_INTEGER - 1} run out of safe integers.`),
    );
    expect(showIds(numberTree(parseTree('(A,B)'), Number.MAX_SAFE_INTEGER - 2))).toBe(
      `(${Number.MAX_SAFE_INTEGER - 1},${Number.MAX_SAFE_INTEGER})${Number.MAX_SAFE_INTEGER - 2}`,
    );
    expect(numberTree(parseTree('A'), Number.MAX_SAFE_INTEGER).id).toBe(Number.MAX_SAFE_INTEGER);
    expect(showIds(numberTree(parseTree('(A,B)'), -5))).toBe('(-4,-3)-5');
  });

  it('copies every field and shares nothing with the input', () => {
    const input = freezeTree(parseTree('(A[a]:[b]1,(B:2,C)x[c]:[d]3)root[r]:[s]4'));
    const numbered = numberTree(input);
    expect(numbered).toEqual({
      id: 0,
      name: 'root',
      length: 4,
      comments: ['r'],
      branchComments: ['s'],
      children: [
        { id: 1, name: 'A', length: 1, comments: ['a'], branchComments: ['b'], children: [] },
        {
          id: 2,
          name: 'x',
          length: 3,
          comments: ['c'],
          branchComments: ['d'],
          children: [
            { id: 3, name: 'B', length: 2, children: [] },
            { id: 4, name: 'C', children: [] },
          ],
        },
      ],
    });
    expect(numbered.children).not.toBe(input.children);
    expect(numbered.comments).not.toBe(input.comments);
    expect(numbered.children[0].branchComments).not.toBe(input.children[0].branchComments);
  });
});

describe('treeNodes and treeLeaves', () => {
  it('list the nodes in preorder and the leaves in drawing order', () => {
    const root = tree('((A,B)x,C,(D,(E,F)y)z)r');
    expect(treeNodes(root).map(node => node.name)).toEqual(['r', 'x', 'A', 'B', 'C', 'z', 'D', 'y', 'E', 'F']);
    expect(treeLeaves(root).map(node => node.name)).toEqual(['A', 'B', 'C', 'D', 'E', 'F']);
    expect(treeLeaves(tree('A')).map(node => node.id)).toEqual([0]);
  });
});

describe('ladderizeTree', () => {
  it('puts the smaller clades first, or last', () => {
    const root = tree('((A,B,C),D,(E,F))');
    expect(show(ladderizeTree(root))).toBe('(D,(E,F),(A,B,C))');
    expect(show(ladderizeTree(root, 'ascending'))).toBe('(D,(E,F),(A,B,C))');
    expect(show(ladderizeTree(root, 'descending'))).toBe('((A,B,C),(E,F),D)');
  });

  it('orders every level, counting leaves and not children', () => {
    expect(show(ladderizeTree(tree('(((A,B),C),D,((E,F,G),(H,I)))')))).toBe('(D,(C,(A,B)),((H,I),(E,F,G)))');
    // The unary chain holds one leaf, the pair two.
    expect(show(ladderizeTree(tree('((A,B),((C)))')))).toBe('(((C)),(A,B))');
  });

  it('keeps clades of the same size in their order, either way', () => {
    const root = tree('((A,B),(C,D),E,F)');
    expect(show(ladderizeTree(root))).toBe('(E,F,(A,B),(C,D))');
    expect(show(ladderizeTree(root, 'descending'))).toBe('((A,B),(C,D),E,F)');
  });

  it('keeps ids and everything the nodes carry', () => {
    const root = tree('((A:1,B:2)x[c]:[d]3,C:4)r');
    const result = ladderizeTree(root);
    expect(show(result)).toBe('(C:4,(A:1,B:2)x[c]:[d]3)r');
    expect(showIds(result)).toBe('(4,(2,3)1)0');
  });

  it('returns the same tree when there is nothing to reorder, and shares what it did not touch', () => {
    const ordered = tree('(D,(C,(A,B)))');
    expect(ladderizeTree(ordered)).toBe(ordered);
    const root = tree('((A,B,C),D,(E,F))');
    expect(ladderizeTree(root).children[2]).toBe(root.children[0]);
  });
});

describe('rotateTreeNode', () => {
  it('reverses the children of the node, and only of it', () => {
    const root = tree('((A,B,C)x,(D,E)y)r');
    expect(show(rotateTreeNode(root, byName(root, 'x').id))).toBe('((C,B,A)x,(D,E)y)r');
    expect(show(rotateTreeNode(root, byName(root, 'y').id))).toBe('((A,B,C)x,(E,D)y)r');
    expect(show(rotateTreeNode(root, root.id))).toBe('((D,E)y,(A,B,C)x)r');
  });

  it('keeps ids and shares the subtrees it did not touch', () => {
    const root = tree('(((A,B)x,C)y,(D,E)z)r');
    const result = rotateTreeNode(root, byName(root, 'x').id);
    expect(show(result)).toBe('(((B,A)x,C)y,(D,E)z)r');
    expect(showIds(result)).toBe('(((4,3)2,5)1,(7,8)6)0');
    expect(result.children[1]).toBe(root.children[1]);
    expect(result.children[0].children[1]).toBe(root.children[0].children[1]);
  });

  it('returns the same tree for a node with fewer than two children', () => {
    const root = tree('((A)x,B)r');
    expect(rotateTreeNode(root, byName(root, 'A').id)).toBe(root);
    expect(rotateTreeNode(root, byName(root, 'x').id)).toBe(root);
  });

  it('rejects an id the tree does not have', () => {
    expect(() => rotateTreeNode(tree('(A,B)'), 7)).toThrow(new Error('The tree has no node with the id 7.'));
  });
});

describe('pruneTree', () => {
  it('drops a leaf and joins the two branches it leaves in line', () => {
    const root = tree('((A:1,B:2):3,(C:4,D:5):6)');
    const result = pruneTree(root, keep('A', 'C', 'D'));
    expect(result && show(result)).toBe('(A:4,(C:4,D:5):6)');
    expect(result && showIds(result)).toBe('(2,(5,6)4)0');
    // The untouched clade is the same object.
    expect(result?.children[1]).toBe(root.children[1]);
  });

  it('replaces a root left with one child, and the new root has no branch above it', () => {
    const root = tree('((A:1,B:2):3,(C:4,D:5)x[c]:[d]6):7');
    const result = pruneTree(root, keep('C', 'D'));
    expect(result && show(result)).toBe('(C:4,D:5)x[c]');
    expect(result && showIds(result)).toBe('(5,6)4');
  });

  it('keeps the length of a root that stays', () => {
    const result = pruneTree(tree('(A:1,B:2,C:3):7'), keep('A', 'C'));
    expect(result && show(result)).toBe('(A:1,C:3):7');
  });

  it('collapses a whole chain of nodes left with one child', () => {
    const root = tree('(((A:1,B:1):1,C:1):1,D:1)');
    const result = pruneTree(root, keep('A'));
    expect(result && show(result)).toBe('A');
    expect(result?.id).toBe(byName(root, 'A').id);
    const two = pruneTree(root, keep('A', 'D'));
    expect(two && show(two)).toBe('(A:3,D:1)');
  });

  it('keeps a node that had a single child all along', () => {
    const root = tree('(((A:1):2,B:3):4,C:5)');
    const result = pruneTree(root, keep('A', 'C'));
    // The node above A and B lost B and is gone; the one that only ever held A is still there.
    expect(result && show(result)).toBe('((A:1):6,C:5)');
    const single = pruneTree(root, keep('A'));
    expect(single && show(single)).toBe('(A:1)');
  });

  it('drops a node that is left with no children at all', () => {
    const result = pruneTree(tree('((A:1,B:1):1,((C:1):1):1,D:1)'), keep('A', 'B', 'D'));
    expect(result && show(result)).toBe('((A:1,B:1):1,D:1)');
  });

  it('counts a missing length as zero next to a known one, and leaves two missing ones missing', () => {
    const result = pruneTree(tree('((A,B:2):3,(C,D:5),(E:1,F))'), keep('A', 'C', 'E'));
    expect(result && show(result)).toBe('(A:3,C,E:1)');
  });

  it('keeps what the surviving child carries and drops what the removed node carried', () => {
    const result = pruneTree(tree('((A[a]:[b]1,B:2)Clade[c]:[d]3,C:4)'), keep('A', 'C'));
    expect(result && show(result)).toBe('(A[a]:[b]4,C:4)');
  });

  it('returns the very same tree when every leaf is kept, and nothing when none is', () => {
    const root = tree('(((A:1):2,B:3)x:4,C:5)r:6');
    expect(pruneTree(root, () => true)).toBe(root);
    expect(pruneTree(root, () => false)).toBeUndefined();
    expect(pruneTree(tree('A:1'), () => true)).toEqual({ id: 0, name: 'A', length: 1, children: [] });
  });

  it('asks about every leaf once', () => {
    const asked: string[] = [];
    pruneTree(tree('((A,B),(C,(D,E)))'), leaf => asked.push(leaf.name ?? '') > 0);
    expect(asked.sort()).toEqual(['A', 'B', 'C', 'D', 'E']);
  });
});

describe('matchTreeLeaves', () => {
  /** Returns the match with leaf names in place of ids, so that the expectations read. */
  function match(text: string, rowNames: string[]): [Record<string, number>, string[], number[]] {
    const root = tree(text);
    const names = new Map(treeLeaves(root).map(leaf => [leaf.id, `${leaf.name ?? ''}#${leaf.id}`]));
    const { rowByLeafId, unmatchedLeafIds, unmatchedRows } = matchTreeLeaves(root, rowNames);
    const pairs: Record<string, number> = {};
    for (const [id, row] of rowByLeafId) pairs[names.get(id) ?? ''] = row;
    return [pairs, unmatchedLeafIds.map(id => names.get(id) ?? ''), [...unmatchedRows]];
  }

  it('pairs leaves and rows of the same name, whatever their order', () => {
    expect(match('((A,B),(C,D))', ['D', 'A', 'C', 'B'])).toEqual([{ 'A#2': 1, 'B#3': 3, 'C#5': 2, 'D#6': 0 }, [], []]);
  });

  it('reports the leaves and the rows that have no pair', () => {
    expect(match('((A,B),(C,D))', ['B', 'X', 'D', 'Y'])).toEqual([{ 'B#3': 0, 'D#6': 2 }, ['A#2', 'C#5'], [1, 3]]);
    expect(match('(A,B)', [])).toEqual([{}, ['A#1', 'B#2'], []]);
  });

  it('reads a run of blanks and underscores as one underscore when the names differ only in that', () => {
    const root = numberTree({
      children: [
        { name: 'Homo sapiens', children: [] },
        { name: 'Pan__troglodytes', children: [] },
        { name: ' Mus musculus ', children: [] },
      ],
    });
    const { rowByLeafId, unmatchedLeafIds, unmatchedRows } = matchTreeLeaves(root, [
      'Mus_musculus',
      'Pan troglodytes',
      'Homo_sapiens',
    ]);
    expect([...rowByLeafId]).toEqual([
      [1, 2],
      [2, 1],
      [3, 0],
    ]);
    expect([unmatchedLeafIds, unmatchedRows]).toEqual([[], []]);
  });

  it('is exact about case and about everything else', () => {
    expect(match('(a,B-1,C.2)', ['A', 'B_1', 'C2'])).toEqual([{}, ['a#1', 'B-1#2', 'C.2#3'], [0, 1, 2]]);
  });

  it('matches nothing to a name that several leaves or several rows have', () => {
    expect(match('(A,A,B,C)', ['A', 'B', 'C', 'C'])).toEqual([{ 'B#3': 1 }, ['A#1', 'A#2', 'C#4'], [0, 2, 3]]);
  });

  it('does not let an exact match hide that the loose names are ambiguous', () => {
    const root = numberTree({
      children: [
        { name: 'A B', children: [] },
        { name: 'A_B', children: [] },
      ],
    });
    // "A B" pairs exactly. "A_B" and "A__B" agree loosely — but so does the pair already made.
    const { rowByLeafId, unmatchedLeafIds, unmatchedRows } = matchTreeLeaves(root, ['A B', 'A__B']);
    expect([[...rowByLeafId], unmatchedLeafIds, unmatchedRows]).toEqual([[[1, 0]], [2], [1]]);
  });

  it('prefers the exact match where a loose one is also there', () => {
    const root = numberTree({
      children: [
        { name: 'A_B', children: [] },
        { name: 'C', children: [] },
      ],
    });
    const { rowByLeafId, unmatchedRows } = matchTreeLeaves(root, ['A B', 'A_B', 'C']);
    // Two rows read "A_B" loosely, so only the exact one is taken.
    expect([[...rowByLeafId], unmatchedRows]).toEqual([
      [
        [1, 1],
        [2, 2],
      ],
      [0],
    ]);
  });

  it('never matches a leaf or a row without a name', () => {
    const root = numberTree({ children: [{ children: [] }, { name: ' ', children: [] }, { name: 'A', children: [] }] });
    const { rowByLeafId, unmatchedLeafIds, unmatchedRows } = matchTreeLeaves(root, ['', ' ', 'A', '_']);
    expect([[...rowByLeafId], unmatchedLeafIds, unmatchedRows]).toEqual([[[3, 2]], [1, 2], [0, 1, 3]]);
  });

  it('matches leaves only: an internal node named like a row is not one', () => {
    expect(match('((A,B)C,D)', ['C', 'D'])).toEqual([{ 'D#4': 1 }, ['A#2', 'B#3'], [0]]);
  });
});
