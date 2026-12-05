import { numberTree, TreeNode, TreeNodeInput } from '../../src/tree';

/**
 * A minimal Newick reader for writing test trees by hand. Deliberately tiny — unquoted names, plain
 * numbers, `[comments]` before the colon (node) or right after it (branch) — so that it is obviously
 * right and shares nothing with the code under test.
 */
export function parseTree(text: string): TreeNodeInput {
  let pos = 0;
  const readComments = (): string[] | undefined => {
    const comments: string[] = [];
    while (text[pos] === '[') {
      const end = text.indexOf(']', pos);
      comments.push(text.slice(pos + 1, end));
      pos = end + 1;
    }
    return comments.length > 0 ? comments : undefined;
  };
  const readNode = (): TreeNodeInput => {
    const children: TreeNodeInput[] = [];
    if (text[pos] === '(') {
      do {
        pos++;
        children.push(readNode());
      } while (text[pos] === ',');
      pos++; // The closing parenthesis.
    }
    const nameStart = pos;
    while (pos < text.length && !'(),:;['.includes(text[pos])) pos++;
    const name = text.slice(nameStart, pos);
    const comments = readComments();
    let length: number | undefined;
    let branchComments: string[] | undefined;
    if (text[pos] === ':') {
      pos++;
      branchComments = readComments();
      const lengthStart = pos;
      while (pos < text.length && !'(),:;['.includes(text[pos])) pos++;
      if (pos > lengthStart) length = Number(text.slice(lengthStart, pos));
    }
    const node: { -readonly [K in keyof TreeNodeInput]: TreeNodeInput[K] } = { children };
    if (name.length > 0) node.name = name;
    if (length !== undefined) node.length = length;
    if (comments) node.comments = comments;
    if (branchComments) node.branchComments = branchComments;
    return node;
  };
  return readNode();
}

/** Reads a hand-written tree and numbers it; the whole tree is frozen, so any write to it throws. */
export function tree(text: string): TreeNode {
  return freezeTree(numberTree(parseTree(text)));
}

/** Writes a tree the way {@link parseTree} reads it. */
export function show(node: TreeNodeInput): string {
  const { name = '', length, comments = [], branchComments = [], children } = node;
  const inner = children.length > 0 ? `(${children.map(show).join(',')})` : '';
  const branch = length === undefined && branchComments.length === 0 ? '' : `:${wrap(branchComments)}${length ?? ''}`;
  return `${inner}${name}${wrap(comments)}${branch}`;
}

/** Writes the ids of a tree in its own shape, each leaf and each closing parenthesis followed by an id. */
export function showIds(node: TreeNode): string {
  const inner = node.children.length > 0 ? `(${node.children.map(showIds).join(',')})` : '';
  return `${inner}${node.id}`;
}

function wrap(comments: readonly string[]): string {
  return comments.map(comment => `[${comment}]`).join('');
}

/** Freezes every node and array of a tree. */
export function freezeTree<T extends TreeNodeInput>(root: T): T {
  const pending: TreeNodeInput[] = [root];
  for (let node = pending.pop(); node !== undefined; node = pending.pop()) {
    Object.freeze(node);
    Object.freeze(node.children);
    if (node.comments) Object.freeze(node.comments);
    if (node.branchComments) Object.freeze(node.branchComments);
    for (const child of node.children) pending.push(child);
  }
  return root;
}

/** Returns the node with the name, which the tree must have exactly once. */
export function byName(root: TreeNode, name: string): TreeNode {
  const found: TreeNode[] = [];
  const pending: TreeNode[] = [root];
  for (let node = pending.pop(); node !== undefined; node = pending.pop()) {
    if (node.name === name) found.push(node);
    for (const child of node.children) pending.push(child);
  }
  if (found.length !== 1) throw new Error(`Expected one node named ${name}, found ${found.length}.`);
  return found[0];
}
