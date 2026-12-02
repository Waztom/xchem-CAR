import React, { useState } from 'react';
import { Alert, Button, Stack, Typography } from '@mui/material';
import {
  api,
  useData,
  useAction,
  QueryState,
  Notice,
  SelectField,
  Actions,
  DataTable,
  download,
  downloadCsv,
} from './shared';
import { useCurrentProjectStore } from '../common/stores/currentProjectStore';

function PlateWells({ plateId }) {
  const wells = useData(`wells/?plate_id=${plateId}`);
  return (
    <Stack spacing={2}>
      <QueryState query={wells} />
      <Button
        disabled={!wells.data?.length}
        onClick={() => downloadCsv(wells.data, `plate-${plateId}-wells.csv`)}
      >
        Export well map CSV
      </Button>
      {wells.data && <DataTable rows={wells.data} />}
    </Stack>
  );
}

function SessionDetails({ id }) {
  const decks = useData(`decks/?otsession_id=${id}`);
  const pipettes = useData(`pipettes/?otsession_id=${id}`);
  const tips = useData(`tipracks/?otsession_id=${id}`);
  const plates = useData(`plates/?otsession_id=${id}`);
  const columns = useData(`columns/?otsession_id=${id}`);
  const [plate, setPlate] = useState('');
  return (
    <Stack spacing={2}>
      {[
        ['Decks', decks],
        ['Pipettes', pipettes],
        ['Tip racks', tips],
        ['Plates', plates],
        ['Columns', columns],
      ].map(([title, query]) => (
        <details key={title}>
          <summary>{title}</summary>
          <QueryState query={query} />
          {query.data && <DataTable rows={query.data} />}
        </details>
      ))}
      <SelectField
        label="Inspect plate wells"
        value={plate}
        onChange={setPlate}
        options={(plates.data || []).map((item) => ({
          value: item.id,
          label: `${item.name || item.role} · slot ${item.index}`,
        }))}
      />
      {!!plate && <PlateWells key={plate} plateId={plate} />}
    </Stack>
  );
}

function ProtocolDetails({ protocol }) {
  const action = useAction();
  const artifacts = useData(`otbatchprotocols/${protocol.id}/artifacts/`);
  const sessions = useData(`otsessions/?otbatchprotocol_id=${protocol.id}`);
  const [file, setFile] = useState('');
  const [session, setSession] = useState('');
  const url = file
    ? `/api/otbatchprotocols/${protocol.id}/artifact/?name=${encodeURIComponent(file)}`
    : '';
  return (
    <Stack spacing={2}>
      {protocol.zipfile ? (
        <Button
          variant="contained"
          component="a"
          href={protocol.zipfile}
          download
        >
          Download complete protocol archive
        </Button>
      ) : (
        <Alert severity="info">
          No archive is available yet. Protocol generation may still be running.
        </Alert>
      )}
      <QueryState query={artifacts} />
      <Actions>
        <SelectField
          label="Protocol artifact"
          value={file}
          onChange={setFile}
          options={artifacts.data?.files || []}
          sx={{ minWidth: 350 }}
        />
        <Button
          disabled={!file || action.busy}
          onClick={() =>
            action.run(async () => {
              const result = await api.get(
                `otbatchprotocols/${protocol.id}/artifact/`,
                { params: { name: file }, responseType: 'text' },
              );
              download(
                result.data,
                file.split('/').pop(),
                file.endsWith('.html') ? 'text/html' : 'text/plain',
              );
            })
          }
        >
          Download selected file
        </Button>
      </Actions>
      {file && (
        <iframe
          title={`Protocol artifact: ${file}`}
          src={url}
          sandbox="allow-scripts"
          style={{
            width: '100%',
            height: 650,
            border: '1px solid #ccc',
            background: '#fff',
          }}
        />
      )}
      <Notice action={action} />
      <Typography variant="h6">Session equipment and wells</Typography>
      <QueryState query={sessions} />
      <SelectField
        label="OT session"
        value={session}
        onChange={setSession}
        options={(sessions.data || []).map((item) => ({
          value: item.id,
          label: `Step ${item.reactionstep} · ${item.sessiontype} · session #${item.id}`,
        }))}
      />
      {!!session && <SessionDetails key={session} id={session} />}
    </Stack>
  );
}

export function ProtocolsPanel() {
  const project = useCurrentProjectStore.useCurrentProject();
  const projects = useData(
    project ? `otprojects/?project_id=${project.id}` : 'otprojects/',
  );
  const batches = useData(
    project ? `batches/?project_id=${project.id}` : 'batches/',
  );
  const [selected, setSelected] = useState('');
  const [protocolId, setProtocolId] = useState('');
  const protocols = useData(
    selected ? `otbatchprotocols/?otproject_id=${selected}` : null,
  );
  const protocol = protocols.data?.find(
    (item) => item.id === Number(protocolId),
  );
  return (
    <Stack spacing={3}>
      <Typography variant="h5">Protocol explorer</Typography>
      <Typography>
        Inspect generated protocols, session visualizations, scripts, material
        orders, solvent preparations, and plate maps. Choose an HTML artifact to
        interact with its deck layout and transfer log.
      </Typography>
      <QueryState query={projects} />
      <QueryState query={batches} />
      <Actions>
        <SelectField
          label="OT protocol run"
          value={selected}
          onChange={(id) => {
            setSelected(id);
            setProtocolId('');
          }}
          options={(projects.data || [])
            .slice()
            .sort((a, b) => b.id - a.id)
            .map((item) => ({
              value: item.id,
              label: `${item.name} · ${new Date(item.init_date).toLocaleString()} (#${item.id})`,
            }))}
          sx={{ minWidth: 380 }}
        />
        <Button
          onClick={() => {
            projects.refetch();
            if (selected) protocols.refetch();
          }}
        >
          Refresh history
        </Button>
      </Actions>
      {!!selected && <QueryState query={protocols} />}
      <SelectField
        label="Batch protocol"
        value={protocolId}
        onChange={setProtocolId}
        options={(protocols.data || []).map((item) => ({
          value: item.id,
          label: `${batches.data?.find((batch) => batch.id === item.batch_id)?.batchtag || `Batch #${item.batch_id}`} · protocol #${item.id}`,
        }))}
      />
      {protocol && <ProtocolDetails key={protocol.id} protocol={protocol} />}
    </Stack>
  );
}

export function BatchProtocols({ batch }) {
  const protocols = useData(`otbatchprotocols/?batch_id=${batch.id}`);
  const [selected, setSelected] = useState('');
  const items = [...(protocols.data || [])].sort((a, b) => b.id - a.id);
  const protocol =
    items.find((item) => String(item.id) === String(selected)) || items[0];
  return (
    <Stack spacing={2}>
      <Typography variant="h6">Protocol files · {batch.batchtag}</Typography>
      <Typography variant="body2">
        View scripts and interactive visualisations in the browser, or download
        the complete archive.
      </Typography>
      <QueryState query={protocols} />
      <Actions>
        <SelectField
          label="Batch protocol"
          value={protocol?.id || ''}
          onChange={setSelected}
          options={items.map((item) => ({
            value: item.id,
            label: `Protocol #${item.id}${item.zipfile ? ' · archive available' : ' · awaiting archive'}`,
          }))}
        />
        <Button onClick={() => protocols.refetch()}>Refresh protocols</Button>
      </Actions>
      {!protocols.isLoading && !protocol && (
        <Alert severity="info">
          No protocols have been generated for this batch. Use Create OT
          Protocol in the project toolbar.
        </Alert>
      )}
      {protocol && <ProtocolDetails key={protocol.id} protocol={protocol} />}
    </Stack>
  );
}
