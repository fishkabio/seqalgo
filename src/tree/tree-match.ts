import { treeLeaves } from './tree-walk';
import { TreeNode } from './types';

/** Which leaf of a tree is which row of an alignment. */
export interface TreeLeafMatch {
  /** For every matched leaf, by its id: the index of its row in the `rowNames` of the call. */
  readonly rowByLeafId: ReadonlyMap<number, number>;
  /** Ids of the leaves with no row, in the order of the tree. */
  readonly unmatchedLeafIds: readonly number[];
  /** Indices of the rows with no leaf, ascending. */
  readonly unmatchedRows: readonly number[];
}

/**
 * Pairs the leaves of a tree with the rows of an alignment by name.
 *
 * First the names that are equal character for character. Then, among what is left, the names that
 * are equal once every run of blanks and underscores is read as one underscore — a tree file may
 * quote `Homo sapiens` where the alignment has `Homo_sapiens`. A name stands for one thing only: one
 * borne by several leaves or several rows is matched to nothing, and for the second pass that is
 * judged on all the names, matched or not, so that an exact match cannot hide an ambiguity. Leaves
 * and rows with no name, or a blank one, are never matched.
 *
 * The row indices are those of this call: turn them into lasting row ids before the rows are
 * reordered or removed.
 */
export function matchTreeLeaves(root: TreeNode, rowNames: readonly string[]): TreeLeafMatch {
  const leaves = treeLeaves(root);
  const leafNames = leaves.map(leaf => leaf.name ?? '');
  const rowByLeaf = new Int32Array(leaves.length).fill(-1);
  const leafByRow = new Int32Array(rowNames.length).fill(-1);
  const pair = (leafKeys: readonly string[], rowKeys: readonly string[]): void => {
    const rows = uniqueIndices(rowKeys);
    for (const [key, leaf] of uniqueIndices(leafKeys)) {
      const row = rows.get(key);
      if (row === undefined || leaf < 0 || row < 0 || rowByLeaf[leaf] >= 0 || leafByRow[row] >= 0) continue;
      rowByLeaf[leaf] = row;
      leafByRow[row] = leaf;
    }
  };
  pair(leafNames, rowNames);
  pair(leafNames.map(looseKey), rowNames.map(looseKey));

  const rowByLeafId = new Map<number, number>();
  const unmatchedLeafIds: number[] = [];
  leaves.forEach((leaf, i) => {
    if (rowByLeaf[i] >= 0) rowByLeafId.set(leaf.id, rowByLeaf[i]);
    else unmatchedLeafIds.push(leaf.id);
  });
  const unmatchedRows: number[] = [];
  leafByRow.forEach((leaf, row) => {
    if (leaf < 0) unmatchedRows.push(row);
  });
  return { rowByLeafId, unmatchedLeafIds, unmatchedRows };
}

/** Returns, for every key that is not blank, the index of the only item that has it, or -1 when several do. */
function uniqueIndices(keys: readonly string[]): Map<string, number> {
  const indices = new Map<string, number>();
  keys.forEach((key, i) => {
    if (key.trim().length > 0) indices.set(key, indices.has(key) ? -1 : i);
  });
  return indices;
}

function looseKey(name: string): string {
  return name.trim().replace(/[\s_]+/g, '_');
}
