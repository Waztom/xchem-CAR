// Both the nested project API and reaction settings API supply the same
// chemistry, as molecule objects and SMILES strings respectively.
export function reactionSmiles(reaction) {
  const side = (items) => {
    if (!Array.isArray(items)) return '';
    const values = items.map((item) =>
      typeof item === 'string' ? item : item?.smiles,
    );
    return values.length &&
      values.every((value) => typeof value === 'string' && value.trim())
      ? values.join('.')
      : '';
  };
  const reactants = side(reaction?.reactants);
  const products = side(reaction?.products);
  return reactants && products ? `${reactants}>>${products}` : '';
}
