import React from 'react';
import Container from 'react-bootstrap/Container';
import Row from 'react-bootstrap/Row';
import Col from 'react-bootstrap/Col';
import { ChemicalStructure } from '../Images/ChemicalStructure';

const IBMStoreAction = ({ action, actionno }) => {
  const actiontype = action.actiontype.capitalize();
  const material = action.material.capitalize();

  return (
    <Container key={actionno}>
      <h5>
        {actionno}. {actiontype}
      </h5>
      <Row>
        <Col>
          <ChemicalStructure value={action.materialsmiles} alt={action.material} />
        </Col>
      </Row>
    </Container>
  );
};

export default IBMStoreAction;
