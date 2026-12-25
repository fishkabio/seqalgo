import { isSupportLabel, midpointRootTree, rerootTree, rerootTreeAtNode } from '../../src/tree';
import { byName, show, showIds, tree } from './tree-test-utils';

/** Roots the hand-written tree on the branch above the node with the name and writes the result. */
function reroot(text: string, name: string, options?: Parameters<typeof rerootTree>[2]): string {
  const root = tree(text);
  return show(rerootTree(root, byName(root, name).id, options));
}

function rerootAt(text: string, name: string, options?: Parameters<typeof rerootTreeAtNode>[2]): string {
  const root = tree(text);
  return show(rerootTreeAtNode(root, byName(root, name).id, options));
}

const midpoint = (text: string): string => show(midpointRootTree(tree(text)));

describe('rerootTree', () => {
  it('puts a new root in the middle of the branch and turns the tree around it', () => {
    // Branch above C: 3 long, so 1.5 on each side. The old root keeps A and B and hangs below C's parent.
    expect(reroot('(A:1,B:2,(C:3,D:4):5)', 'C')).toBe('(C:1.5,((A:1,B:2):5,D:4):1.5)');
  });

  it('puts the root where it is told along the branch', () => {
    expect(reroot('(A:1,B:2,C:4)', 'C', { position: 0.25 })).toBe('(C:1,(A:1,B:2):3)');
    expect(reroot('(A:1,B:2,C:4)', 'C', { position: 0 })).toBe('(C:0,(A:1,B:2):4)');
    expect(reroot('(A:1,B:2,C:4)', 'C', { position: 1 })).toBe('(C:4,(A:1,B:2):0)');
  });

  it('works on a tree with no lengths', () => {
    expect(reroot('(A,B,(C,D))', 'C')).toBe('(C,((A,B),D))');
    expect(reroot('(A,B,(C,D))', 'C', { position: 0.9 })).toBe('(C,((A,B),D))');
  });

  it('roots on the branch above an internal node as well', () => {
    expect(reroot('(A:1,B:2,((C:1,D:1)x:2,E:3)y:4)', 'x')).toBe('((C:1,D:1)x:1,((A:1,B:2):4,E:3)y:1)');
  });

  it('gives the new root an id of its own and keeps all the others', () => {
    const root = tree('(A:1,B:2,(C:3,D:4):5)');
    expect(showIds(root)).toBe('(1,2,(4,5)3)0');
    expect(showIds(rerootTree(root, 4))).toBe('(4,((1,2)0,5)3)6');
    expect(showIds(rerootTree(root, 4, { rootId: 100 }))).toBe('(4,((1,2)0,5)3)100');
  });

  it('shares the subtrees it did not turn', () => {
    const root = tree('((A:1,B:2):1,(C:3,D:4):5,(E:1,F:1):1)');
    const result = rerootTree(root, byName(root, 'C').id);
    expect(show(result)).toBe('(C:1.5,(((A:1,B:2):1,(E:1,F:1):1):5,D:4):1.5)');
    const oldRoot = result.children[1].children[0];
    expect(oldRoot.children[0]).toBe(root.children[0]);
    expect(oldRoot.children[1]).toBe(root.children[2]);
    expect(result.children[1].children[1]).toBe(byName(root, 'D'));
  });

  describe('the old root', () => {
    it('is taken out when it is left with one child, and its two branches become one', () => {
      expect(reroot('((A:1,B:2):3,(C:4,D:5):6)', 'A')).toBe('(A:0.5,((C:4,D:5):9,B:2):0.5)');
      const root = tree('((A:1,B:2):3,(C:4,D:5):6)');
      expect(showIds(root)).toBe('((2,3)1,(5,6)4)0');
      expect(showIds(rerootTree(root, 2))).toBe('(2,((5,6)4,3)1)7');
    });

    it('stays, with its single child, when it has a name or comments to lose', () => {
      expect(reroot('((A:1,B:2):3,(C:4,D:5):6)Root', 'A')).toBe('(A:0.5,(((C:4,D:5):6)Root:3,B:2):0.5)');
      expect(reroot('((A:1,B:2):3,(C:4,D:5):6)[&height=9]', 'A')).toBe('(A:0.5,(((C:4,D:5):6)[&height=9]:3,B:2):0.5)');
    });

    it('loses its own length and branch comments: a stem that led nowhere', () => {
      expect(reroot('(A:1,B:2,(C:3,D:4):5):[&stem]7', 'C')).toBe('(C:1.5,((A:1,B:2):5,D:4):1.5)');
    });

    it('never turns into a leaf when it was a mere stem, named or not', () => {
      expect(reroot('((A:1,B:2):3)Origin', 'A')).toBe('(A:0.5,B:2.5)');
      expect(reroot('(((A:1,B:2):3):4):5', 'A')).toBe('(A:0.5,B:2.5)');
      // The stem above the topmost branching node goes entirely, whatever hangs lower stays.
      expect(reroot('((((A:1,B:2):1,C:1):3)Origin:4)', 'A')).toBe('(A:0.5,(C:2,B:2):0.5)');
    });

    it('keeps a single-child node that lies between the old root and the new', () => {
      expect(reroot('(((A:1,B:2):3)knee:4,C:5,D:6)', 'A')).toBe('(A:0.5,(((C:5,D:6):4)knee:3,B:2):0.5)');
    });
  });

  describe('what a branch carries goes with the branch', () => {
    it('moves branch comments along the turned branches', () => {
      expect(reroot('((A:1,B:2):[&r=1]3,C:[&r=2]4,D:5)', 'A')).toBe('(A:0.5,((C:[&r=2]4,D:5):[&r=1]3,B:2):0.5)');
    });

    it('leaves the comments of the cut branch on the half that leads to the node', () => {
      expect(reroot('(A:[&x]2,B:1,C:1)', 'A')).toBe('(A:[&x]1,(B:1,C:1):1)');
      expect(reroot('((A:1,B:1)90:[&x]2,C:1,D:1)', '90')).toBe('((A:1,B:1)90:[&x]1,(C:1,D:1):1)');
    });

    it('moves a support value to the node that now stands below its branch', () => {
      // 90 scores the split AB|CD. After the turn the branch that makes this split hangs above (A,B).
      expect(reroot('(A:1,B:2,(C:3,D:4)90:5)', 'C')).toBe('(C:1.5,((A:1,B:2)90:5,D:4):1.5)');
      expect(reroot('(A:1,B:2,(C:3,D:4)0.98:5)', 'C')).toBe('(C:1.5,((A:1,B:2)0.98:5,D:4):1.5)');
      expect(reroot('(A:1,B:2,(C:3,D:4)95.2/100:5)', 'C')).toBe('(C:1.5,((A:1,B:2)95.2/100:5,D:4):1.5)');
      expect(reroot('(A:1,B:2,(C:3,D:4)1e-2:5)', 'C')).toBe('(C:1.5,((A:1,B:2)1e-2:5,D:4):1.5)');
    });

    it('moves each support value one branch along a longer path', () => {
      // Splits: 70 = AB|rest, 80 = ABC|DE. The root goes above A.
      expect(reroot('(((A:1,B:1)70:1,C:1)80:1,D:1,E:1)', 'A')).toBe('(A:0.5,(((D:1,E:1)80:1,C:1)70:1,B:1):0.5)');
    });

    it('keeps a single copy of the support of the branch the root lands on', () => {
      expect(reroot('((A:1,B:1)90:2,C:1,D:1)', '90')).toBe('((A:1,B:1)90:1,(C:1,D:1):1)');
    });

    it('passes the support of a removed old root on to the branch that absorbs it, unless that has its own', () => {
      expect(reroot('((A:1,B:2)80:3,(C:4,D:5):6)', 'A')).toBe('(A:0.5,((C:4,D:5)80:9,B:2):0.5)');
      expect(reroot('((A:1,B:2)80:3,(C:4,D:5)70:6)', 'A')).toBe('(A:0.5,((C:4,D:5)70:9,B:2):0.5)');
      expect(reroot('((A:1,B:2):[&b]3,(C:4,D:5):6)', 'A')).toBe('(A:0.5,((C:4,D:5):[&b]9,B:2):0.5)');
      expect(reroot('((A:1,B:2):[&b]3,(C:4,D:5):[&c]6)', 'A')).toBe('(A:0.5,((C:4,D:5):[&c]9,B:2):0.5)');
    });

    it('never makes a support value the name of a leaf', () => {
      expect(reroot('((A:1,B:2)80:3,C:6)', 'A')).toBe('(A:0.5,(C:9,B:2):0.5)');
    });

    it('drops a number that labels the old root: a root has no branch to score', () => {
      expect(reroot('(A:1,B:2,(C:3,D:4)90:5)100', 'C')).toBe('(C:1.5,((A:1,B:2)90:5,D:4):1.5)');
    });
  });

  describe('what a node carries stays on the node', () => {
    it('keeps node comments where they are while the support moves past them', () => {
      expect(reroot('((A:1,B:2)95[&height=2]:3,C:4,D:5)[&height=9]', 'A')).toBe(
        '(A:0.5,((C:4,D:5)95[&height=9]:3,B:2)[&height=2]:0.5)',
      );
    });

    it('keeps a label that is a name on its node', () => {
      expect(reroot('((A:1,B:2)Primates:3,C:4,D:5)', 'A')).toBe('(A:0.5,((C:4,D:5):3,B:2)Primates:0.5)');
    });

    it('lets a name stay and drops the support that arrives at the same node', () => {
      expect(reroot('((A:1,B:2)90:3,C:4,D:5)Root', 'A')).toBe('(A:0.5,((C:4,D:5)Root:3,B:2):0.5)');
    });

    it('treats every label as a name when told that labels are not support', () => {
      expect(reroot('(A:1,B:2,(C:3,D:4)90:5)', 'C', { supportLabels: false })).toBe('(C:1.5,((A:1,B:2):5,D:4)90:1.5)');
      expect(reroot('((A:1,B:2)7:3,(C:4,D:5)8:6)9', 'A', { supportLabels: false })).toBe(
        '(A:0.5,(((C:4,D:5)8:6)9:3,B:2)7:0.5)',
      );
    });
  });

  describe('a root with two children is a point on a branch', () => {
    it('moves along that branch, keeping the root node', () => {
      const root = tree('(A:2,B:8)r[c]');
      const result = rerootTree(root, byName(root, 'A').id);
      expect(show(result)).toBe('(A:5,B:5)r[c]');
      expect(showIds(result)).toBe('(1,2)0');
      expect(reroot('(A:2,B:8)', 'A', { position: 0.25 })).toBe('(A:2.5,B:7.5)');
      expect(reroot('(A:2,B:8)', 'B', { position: 0.25 })).toBe('(A:7.5,B:2.5)');
      expect(reroot('((A:1,B:1)90:2,(C:1,D:1):6)', '90')).toBe('((A:1,B:1)90:4,(C:1,D:1):4)');
    });

    it('counts a missing length on one side as zero', () => {
      expect(reroot('(A,B:8)', 'A')).toBe('(A:4,B:4)');
    });

    it('returns the same tree when the root is there already or the branch has no length', () => {
      const rooted = tree('(A:5,B:5)');
      expect(rerootTree(rooted, 1)).toBe(rooted);
      const bare = tree('(A,(B,C))');
      expect(rerootTree(bare, 1)).toBe(bare);
      expect(rerootTree(bare, 2, { position: 0.1 })).toBe(bare);
    });
  });

  it('returns the same tree for the root, and when nothing lies on the other side of the branch', () => {
    const root = tree('(A:1,B:2,C:3)');
    expect(rerootTree(root, root.id)).toBe(root);
    const stem = tree('((A:1,B:2):3)');
    expect(rerootTree(stem, stem.children[0].id)).toBe(stem);
    const single = tree('(A:1)');
    expect(rerootTree(single, 1)).toBe(single);
  });

  it('refuses a root id that a node of the tree already has, or that is not an integer', () => {
    const root = tree('(A:1,B:2,C:3)');
    expect(() => rerootTree(root, 1, { rootId: 1 })).toThrow(new Error('The tree already has a node with the id 1.'));
    expect(() => rerootTree(root, 1, { rootId: 0 })).toThrow(new Error('The tree already has a node with the id 0.'));
    expect(() => rerootTree(root, 1, { rootId: 1.5 })).toThrow(new Error('A node id must be a safe integer, got 1.5.'));
    expect(() => midpointRootTree(tree('(A:1,B:2,C:8)'), { rootId: 3 })).toThrow(
      new Error('The tree already has a node with the id 3.'),
    );
    // Where no root node is made the id is not looked at.
    expect(show(rerootTree(tree('(A:2,B:8)'), 1, { rootId: 1 }))).toBe('(A:5,B:5)');
  });

  it('refuses to slide along a branch too long to measure', () => {
    const huge = 2 ** 1023;
    expect(() => rerootTree(tree(`(A:${huge},B:${huge})`), 1)).toThrow(
      new Error('The branch lengths of the tree are too large to add up.'),
    );
  });

  it('rejects an unknown id and a position off the branch', () => {
    const root = tree('(A:1,B:2,C:3)');
    expect(() => rerootTree(root, 9)).toThrow(new Error('The tree has no node with the id 9.'));
    expect(() => rerootTree(root, 1, { position: 1.5 })).toThrow(
      new Error('Root position must be a number from 0 to 1, got 1.5.'),
    );
    expect(() => rerootTree(root, 1, { position: -0.1 })).toThrow(
      new Error('Root position must be a number from 0 to 1, got -0.1.'),
    );
    expect(() => rerootTree(root, 1, { position: NaN })).toThrow(
      new Error('Root position must be a number from 0 to 1, got NaN.'),
    );
  });
});

describe('rerootTreeAtNode', () => {
  it('makes the node the root, with what was above it as its last child', () => {
    expect(rerootAt('(A:1,B:2,(C:3,D:4)x:5)', 'x')).toBe('(C:3,D:4,(A:1,B:2):5)x');
    const root = tree('(A:1,B:2,(C:3,D:4)x:5)');
    expect(showIds(rerootTreeAtNode(root, 3))).toBe('(4,5,(1,2)0)3');
  });

  it('hands its branch — length, comments, support — to that child', () => {
    expect(rerootAt('(A:1,B:2,(C:3,D:4)90[&c]:[&b]5)', '90')).toBe('(C:3,D:4,(A:1,B:2)90:[&b]5)[&c]');
    expect(rerootAt('(A:1,B:2,(C:3,D:4)Clade[&c]:[&b]5)', 'Clade')).toBe('(C:3,D:4,(A:1,B:2):[&b]5)Clade[&c]');
    expect(rerootAt('(A:1,B:2,(C:3,D:4)90:5)', '90', { supportLabels: false })).toBe('(C:3,D:4,(A:1,B:2):5)90');
  });

  it('turns every branch on the way to the old root', () => {
    expect(rerootAt('(((A:1,B:1)x:1,C:1)80:1,D:1,E:1)', 'x')).toBe('(A:1,B:1,((D:1,E:1)80:1,C:1):1)x');
  });

  it('takes the old root out when it is left with one child', () => {
    expect(rerootAt('((A:1,B:2)x:3,(C:4,D:5):6)', 'x')).toBe('(A:1,B:2,(C:4,D:5):9)x');
  });

  it('just sheds the stem when nothing branches above the node', () => {
    expect(rerootAt('(((A:1,B:2)x:3):4)Origin', 'x')).toBe('(A:1,B:2)x');
  });

  it('returns the same tree for the root and rejects a leaf', () => {
    const root = tree('(A:1,B:2,(C:3,D:4)x:5)');
    expect(rerootTreeAtNode(root, root.id)).toBe(root);
    expect(() => rerootTreeAtNode(root, 1)).toThrow(
      new Error('A leaf cannot be made the root: root on the branch above it instead.'),
    );
    expect(() => rerootTreeAtNode(root, 42)).toThrow(new Error('The tree has no node with the id 42.'));
  });
});

describe('midpointRootTree', () => {
  it('moves the root of a two-leaf tree to the middle', () => {
    expect(midpoint('(A:1,B:9)')).toBe('(A:5,B:5)');
  });

  it('roots inside a branch, halfway along the longest path', () => {
    // Longest path B–C = 2 + 8 = 10; the middle is 5 from C, on C's branch.
    expect(midpoint('(A:1,B:2,C:8)')).toBe('(C:5,(A:1,B:2):3)');
    // Longest path A–C = 2 + 4 + 2 = 8; the middle is 4 from A, halfway up the branch above (A,B).
    expect(midpoint('((A:2,B:2):4,C:2,D:1)')).toBe('((A:2,B:2):2,(C:2,D:1):2)');
  });

  it('slides a two-child root along its branch', () => {
    // Longest path A–C (or B–C) = 1 + 1 + 7 = 9; the middle is 4.5 from C.
    expect(midpoint('((A:1,B:1):1,C:7)')).toBe('((A:1,B:1):3.5,C:4.5)');
  });

  it('makes a node the root when the middle falls on it', () => {
    // Longest path A–C = 3 + 2 + 1 = 6; 3 from A is exactly the node above A and B.
    expect(midpoint('((A:3,B:1):2,C:1,D:1)')).toBe('(A:3,B:1,(C:1,D:1):2)');
  });

  it('takes the first of several longest paths in the order of the tree', () => {
    // A–C, A–D, B–C and B–D are all 4 long and share their middle; so do paths of a balanced tree.
    const balanced = tree('((A:1,B:1):1,(C:1,D:1):1)');
    expect(midpointRootTree(balanced)).toBe(balanced);
    // B–C and B–D are both 6 long; their middle is the same point, 3 from B.
    expect(midpoint('(A:1,B:4,(C:1,D:1):1)')).toBe('(B:3,(A:1,(C:1,D:1):1):1)');
  });

  it('counts a missing length as zero', () => {
    expect(midpoint('(A,B:4,C:2)')).toBe('(B:3,(A,C:2):1)');
  });

  it('takes negative lengths as they are, so that the root is halfway as the lengths add up', () => {
    // Longest path B–C = 4 + 2; A's negative branch reaches less far.
    expect(midpoint('(A:-1,B:4,C:2)')).toBe('(B:3,(A:-1,C:2):1)');
    // C–D = 4 + 2 = 6 is the longest: A–C is only 1 - 1 + 4.
    expect(midpoint('((A:1,B:1):-1,C:4,D:2)')).toBe('(C:3,((A:1,B:1):-1,D:2):1)');
    // Under a two-child root: A–C = 4 - 4 + 10 = 10, so the root goes 5 from C and 1 above (A,B).
    expect(midpoint('((A:4,B:4):-4,C:10)')).toBe('((A:4,B:4):1,C:5)');
    // The sibling branch may even come out negative: C–B = 10 - 15 + 20 = 15, the root is 7.5 from each.
    expect(midpoint('(C:10,(B:20):-15)')).toBe('(C:7.5,(B:20):-12.5)');
  });

  it('ignores lengths above the topmost fork when deciding that a tree has no lengths', () => {
    // The 7 is on a stem, on no path between leaves: the tree is measured in branches, like ((A,(B,C))).
    expect(midpoint('((A,(B,C)):7)')).toBe('(B,C,A)');
    expect(midpoint('(((A,(B,C)):7):2):1')).toBe('(B,C,A)');
  });

  it('halves a path whose two arms nearly overflow when subtracted', () => {
    // Powers of two, so that every sum here is exact. A–B = 1.5h - 0.5h = h, with h = 2^1023: the root
    // goes h/2 from each, though the difference of the two arms, 2h, is past the largest number.
    const huge = 2 ** 1023;
    const once = midpointRootTree(tree(`(A:${1.5 * huge},B:${-0.5 * huge})`));
    expect(once.children.map(child => [child.name, child.length])).toEqual([
      ['A', huge / 2],
      ['B', huge / 2],
    ]);
    expect(midpointRootTree(once)).toBe(once);
  });

  it('slides a root whose two branches are too large to add up, when what is left of each is not', () => {
    // A–B = h + h - h = h with h = 2^1023: the root goes h/2 from A, which leaves 1.5h above B's side.
    const huge = 2 ** 1023;
    const once = midpointRootTree(tree(`(A:${huge},(B:${-huge}):${huge})`));
    expect(once.children.map(child => child.length)).toEqual([huge / 2, 1.5 * huge]);
    expect(midpointRootTree(once)).toBe(once);
  });

  it('leaves alone a path too short to have a middle', () => {
    const root = tree('(A:5e-324,B:0)');
    expect(midpointRootTree(root)).toBe(root);
  });

  it('finds the middle of a path whose two arms nearly cancel out', () => {
    // A–B = 1 - (1 - 2^-53) = 2^-53: the root goes 2^-54 from each leaf, and that is exact.
    const once = midpointRootTree(tree('(A:1,B:-0.9999999999999999)'));
    expect(once.children.map(child => [child.name, child.length])).toEqual([
      ['A', 2 ** -54],
      ['B', 2 ** -54],
    ]);
    expect(midpointRootTree(once)).toBe(once);
  });

  it('descends from a single-child node to its child only when nothing lies between them', () => {
    // A–B = 1 + 1 + 2 = 4, so the middle is the node U itself. Below U eight tiny branches lead to B:
    // each is within rounding of nothing, but they are not nothing.
    const tiny = 2 ** -40;
    const root = tree(`(A:1,C:0,${'('.repeat(9)}B:${2 - 8 * tiny}${`):${tiny}`.repeat(8)})U:1)`);
    const result = midpointRootTree(root);
    expect([result.id, result.name]).toEqual([byName(root, 'U').id, 'U']);
    // With no length at all between them, the node that forks is the one to take.
    expect(midpoint('(A:1,C:0,(((B:2,D:2)F:0):0)U:1)')).toBe('(B:2,D:2,(((A:1,C:0):1)U:0):0)F');
  });

  it('refuses lengths too large to add up', () => {
    expect(() => midpointRootTree(tree('(A:1.6e308,B:8e307)'))).toThrow(
      new Error('The branch lengths of the tree are too large to add up.'),
    );
  });

  it('measures a tree with no lengths in branches', () => {
    // A–C is three branches (the two under the root being one): its middle is inside the branch above (C,D).
    expect(midpoint('(A,(B,(C,D)))')).toBe('((C,D),(B,A))');
    // Four branches from A to C: the middle is the node above B.
    expect(midpoint('(A,E,(B,(C,D)))')).toBe('(B,(C,D),(A,E))');
    // The stem of the root is not a branch between leaves, so this tree has no lengths either.
    expect(midpoint('(A,B,(C,D)):5')).toBe('((C,D),(A,B))');
  });

  it('does not count a single-child node, or a two-child root under a stem, as a fork', () => {
    // Under the stem the tree starts with two children: A–B is two branches, and their middle is the node above B and C.
    expect(midpoint('((A,(B,C)))')).toBe('(B,C,A)');
    // The bend above (C,D) splits no branch: A–C is three branches, as in (A,(B,(C,D))).
    expect(midpoint('(A,(B,((C,D))x))')).toBe('(((C,D))x,(B,A))');
  });

  it('returns the same tree when it is rooted at the midpoint already', () => {
    for (const text of ['((A:1,B:1):2,C:3)', '(A:3,B:1,(C:1,D:1):2)', '((A,B),(C,D))', '((C,D),(B,A))', '(A:5,B:5)']) {
      const root = tree(text);
      expect(midpointRootTree(root)).toBe(root);
    }
  });

  it('changes nothing the second time', () => {
    const texts = [
      '(A:1,B:2,C:8)',
      '((A:1,B:1):1,C:7)',
      '((A:3,B:1):2,C:1,D:1)',
      '(A,(B,(C,D)))',
      '(A,E,(B,(C,D)))',
      '(A:0.1,B:0.7,(C:0.3,D:0.2):0.9)',
      '((A,(B,C)))',
      '(A,(B,((C,D))x))',
      '((A:4,B:4):-4,C:10)',
      '(C:10,(B:20):-15)',
      '((A:1,B:1):-1,C:4,D:2)',
      '((A,(B,C)):7)',
      // A named two-child root stays behind as a single-child node when the root moves away.
      '((A,B),((C,D),(E,(F,G))))Root',
    ];
    for (const text of texts) {
      const once = midpointRootTree(tree(text));
      expect(midpointRootTree(once)).toBe(once);
    }
  });

  it('returns the same tree when there is no path to halve', () => {
    // With negative lengths the longest path may add up to nothing or less: that is no path to halve either.
    for (const text of ['A', '(A:1)', '((A:1):2)', '(A:0,B:0)', '(A:-1,B:-2)', '(A:2,B:-2)', '(A:-1,B:-3,C:-1)']) {
      const root = tree(text);
      expect(midpointRootTree(root)).toBe(root);
    }
  });

  it('keeps ids, and names the new root as it is told', () => {
    const root = tree('(A:1,B:2,C:8)');
    expect(showIds(midpointRootTree(root))).toBe('(3,(1,2)0)4');
    expect(showIds(midpointRootTree(root, { rootId: 50 }))).toBe('(3,(1,2)0)50');
  });

  it('moves support values as rerooting does', () => {
    // Longest path E–A = 8 + 1 + 1 = 10; the middle is 5 from E. 80 scores AB|CDE, so it ends up on (A,B).
    expect(midpoint('(A:1,B:1,((C:1,D:1)90:1,E:8)80:1)')).toBe('(E:5,((C:1,D:1)90:1,(A:1,B:1)80:1):3)');
  });
});

describe('isSupportLabel', () => {
  it('takes a number for a support value, however it is written', () => {
    for (const label of ['95', '100', '0.98', '.5', '1.', '1e-3', '9.5E+1', '0']) {
      expect(isSupportLabel(label)).toBe(true);
    }
  });

  it('takes several numbers joined with a slash, as IQ-TREE writes two supports at once', () => {
    expect(isSupportLabel('95.2/100')).toBe(true);
    expect(isSupportLabel('0.9/87/1')).toBe(true);
  });

  it('takes anything else for a name', () => {
    for (const label of ['', 'Mammalia', 'clade1', '95%', '-1', '+5', '95/', '/95', '9 5', 'NaN', '1e', '0x10']) {
      expect(isSupportLabel(label)).toBe(false);
    }
  });
});
