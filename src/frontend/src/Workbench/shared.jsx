import React, { useState } from 'react';
import axios from 'axios';
import { useQuery, useQueryClient } from 'react-query';
import {
  Alert,
  Button,
  CircularProgress,
  Stack,
  Table,
  TableBody,
  TableCell,
  TableContainer,
  TableHead,
  TableRow,
  TextField,
  MenuItem,
} from '@mui/material';

export const api = axios.create({ baseURL: '/api/' });
export const errorText = (error) => {
  const data = error?.response?.data;
  return typeof data === 'string'
    ? data
    : data
      ? JSON.stringify(data)
      : error.message;
};
export const useData = (endpoint) =>
  useQuery(
    ['workbench', endpoint],
    async () => (await api.get(endpoint)).data,
    {
      suspense: false,
      retry: false,
      enabled: !!endpoint,
      staleTime: 0,
    },
  );
export function useAction() {
  const [busy, setBusy] = useState(false);
  const [notice, setNotice] = useState(null);
  const client = useQueryClient();
  const run = async (fn, message) => {
    setBusy(true);
    setNotice(null);
    try {
      const result = await fn();
      if (message) {
        setNotice({ severity: 'success', text: message });
        await client.invalidateQueries();
      }
      return result;
    } catch (error) {
      setNotice({ severity: 'error', text: errorText(error) });
      return undefined;
    } finally {
      setBusy(false);
    }
  };
  return { busy, run, notice, setNotice };
}
export const Notice = ({ action }) =>
  action.notice ? (
    <Alert
      severity={action.notice.severity}
      sx={{ whiteSpace: 'pre-wrap', overflowWrap: 'anywhere' }}
    >
      {action.notice.text}
    </Alert>
  ) : null;
export const QueryState = ({ query }) =>
  query.isLoading ? (
    <CircularProgress size={24} aria-label="Loading" />
  ) : query.isError ? (
    <Alert severity="error">
      {errorText(query.error)}{' '}
      <Button onClick={() => query.refetch()}>Retry</Button>
    </Alert>
  ) : null;
export const lines = (text) =>
  text
    .split(/\r?\n/)
    .map((value) => value.trim())
    .filter(Boolean);
export function download(data, name, type = 'application/json') {
  const url = URL.createObjectURL(
    new Blob(
      [typeof data === 'string' ? data : JSON.stringify(data, null, 2)],
      { type },
    ),
  );
  const link = document.createElement('a');
  link.href = url;
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
export function downloadCsv(rows, name) {
  if (!rows.length) return;
  const keys = [...new Set(rows.flatMap((row) => Object.keys(row)))];
  const cell = (value) =>
    `"${String(Array.isArray(value) ? value.join('; ') : (value ?? '')).replaceAll('"', '""')}"`;
  download(
    [
      keys.map(cell).join(','),
      ...rows.map((row) => keys.map((key) => cell(row[key])).join(',')),
    ].join('\r\n'),
    name,
    'text/csv',
  );
}
export const DataTable = ({ rows }) =>
  rows?.length ? (
    <TableContainer
      sx={{ maxHeight: 400, border: '1px solid', borderColor: 'divider' }}
    >
      <Table size="small" stickyHeader>
        <TableHead>
          <TableRow>
            {Object.keys(rows[0]).map((key) => (
              <TableCell key={key}>{key.replaceAll('_', ' ')}</TableCell>
            ))}
          </TableRow>
        </TableHead>
        <TableBody>
          {rows.map((row, index) => (
            <TableRow key={row.id ?? index}>
              {Object.keys(rows[0]).map((key) => (
                <TableCell
                  key={key}
                  sx={{ maxWidth: 300, overflowWrap: 'anywhere' }}
                >
                  {typeof row[key] === 'object'
                    ? JSON.stringify(row[key])
                    : String(row[key] ?? '')}
                </TableCell>
              ))}
            </TableRow>
          ))}
        </TableBody>
      </Table>
    </TableContainer>
  ) : (
    <Alert severity="info">No records found.</Alert>
  );
export const SelectField = ({ label, value, onChange, options, ...props }) => (
  <TextField
    select
    size="small"
    label={label}
    value={value ?? ''}
    onChange={(event) => onChange(event.target.value)}
    sx={{ minWidth: 180 }}
    {...props}
  >
    <MenuItem value="">Select…</MenuItem>
    {options.map((option) => (
      <MenuItem key={option.value ?? option} value={option.value ?? option}>
        {option.label ?? option}
      </MenuItem>
    ))}
  </TextField>
);
export const Actions = ({ children }) => (
  <Stack direction="row" spacing={1} useFlexGap flexWrap="wrap">
    {children}
  </Stack>
);
