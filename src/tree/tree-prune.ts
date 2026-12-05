import { addLengths, indexTree, makeNode } from './tree-node';
import { TreeNode } from './types';

/**
 * Cuts the tree down to the leaves the predicate keeps.
 *
 * A dropped leaf disappears, and so does a node left with no children. A node that is left with ONE
 * child because of the cut is taken out: the child takes its place, the two branch lengths add up (a
 * missing one counts as zero next to a known one), and the child keeps its own label and comments. A
 * node that had a single child to begin with, and still has it, stays — so keeping every leaf returns
 * the very same tree.
 *
 * When the root itself is taken out, the node that becomes the root loses its length and branch
 * comments: there is no branch above a root.
 * @param keepLeaf Called once for every leaf, in no particular order.
 * @returns The cut tree, or undefined when no leaf is kept.
 */
export function pruneTree(root: TreeNode, keepLeaf: (leaf: TreeNode) => boolean): TreeNode | undefined {
  const { nodes, parents } = indexTree(root);
  const rebuilt: (TreeNode | undefined)[] = new Array<TreeNode | undefined>(nodes.length);
  // Positions of the children of each node; reverse preorder meets them right to left.
  const childPositions: number[][] = nodes.map(() => []);
  for (let position = nodes.length - 1; position >= 0; position--) {
    const node = nodes[position];
    if (node.children.length === 0) {
      rebuilt[position] = keepLeaf(node) ? node : undefined;
    } else {
      const kept: TreeNode[] = [];
      for (const childPosition of childPositions[position].reverse()) {
        const child = rebuilt[childPosition];
        if (child !== undefined) kept.push(child);
      }
      if (kept.length === 0) {
        rebuilt[position] = undefined;
      } else if (kept.length === 1 && node.children.length > 1) {
        const [child] = kept;
        rebuilt[position] = makeNode({ ...child, length: addLengths(node.length, child.length) });
      } else {
        const same = kept.length === node.children.length && kept.every((child, i) => child === node.children[i]);
        rebuilt[position] = same ? node : makeNode({ ...node, children: kept });
      }
    }
    const parent = parents[position];
    if (parent >= 0) childPositions[parent].push(position);
  }
  const result = rebuilt[0];
  if (result === undefined || result.id === root.id) return result;
  const { id, name, comments, children } = result;
  return makeNode({ id, name, comments, children });
}
