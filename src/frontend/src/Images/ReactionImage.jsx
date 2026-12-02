import React from 'react';
import { ChemicalStructure } from './ChemicalStructure';

const ReactionImage = React.forwardRef(function ReactionImage(
  { reaction, ...props },
  ref,
) {
  return (
    <span ref={ref} {...props}>
      <ChemicalStructure
        reaction={reaction}
        alt="Reaction scheme"
        width={600}
        height={180}
      />
    </span>
  );
});
export default ReactionImage;
