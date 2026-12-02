import React from 'react';
import Container from 'react-bootstrap/Container';
import Row from 'react-bootstrap/Row';
import Col from 'react-bootstrap/Col';
import { ChemicalStructure } from '../Images/ChemicalStructure';

import SetQuantity from '../SetActionInputs/SetQuantity.jsx';

const IBMMakeSolutionAction = ({ action, actionno, updateAction }) => {
  const actiontype = action.actiontype.capitalize();

  return (
    <Container>
      <h5>
        {actionno}. {actiontype}
      </h5>
      <Row>
        <Col>
          <ChemicalStructure
            width={350}
            height={350}
            value={action.solutesmiles}
            alt={action.solute}
          />
          <SetQuantity
            action={action}
            updateAction={updateAction}
            name={'solute'}
          ></SetQuantity>
          <ChemicalStructure
            width={350}
            height={350}
            value={action.solventsmiles}
            alt={action.solvent}
          />
          <SetQuantity
            action={action}
            updateAction={updateAction}
            name={'solvent'}
          ></SetQuantity>
        </Col>
      </Row>
    </Container>
  );
};

export default IBMMakeSolutionAction;
