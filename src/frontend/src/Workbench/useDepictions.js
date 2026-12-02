import { useEffect, useState } from 'react';
import { useQuery } from 'react-query';
import { api, errorText } from './shared';

// Shared query keys deduplicate repeated reagent thumbnails in long recipes.
export function useDepictions(structures, kind, thumbnail = false) {
  const text = structures.filter((value) => value?.trim()).join('\n');
  const [request, setRequest] = useState({ text, kind, thumbnail });
  useEffect(() => {
    const timer = setTimeout(() => setRequest({ text, kind, thumbnail }), 350);
    return () => clearTimeout(timer);
  }, [text, kind, thumbnail]);
  const ready =
    request.text === text &&
    request.kind === kind &&
    request.thumbnail === thumbnail;
  const query = useQuery(
    ['workbench-depiction', request.kind, request.text, request.thumbnail],
    async ({ signal }) =>
      (
        await api.post(
          'chemistry/depict/',
          {
            kind: request.kind,
            structures: request.text.split('\n'),
            thumbnail: request.thumbnail,
          },
          { signal },
        )
      ).data,
    {
      enabled: ready && !!text,
      suspense: false,
      retry: false,
      staleTime: 10 * 60 * 1000,
    },
  );
  return {
    text,
    current: !ready
      ? null
      : query.isError
        ? { error: errorText(query.error) }
        : query.data || null,
  };
}
