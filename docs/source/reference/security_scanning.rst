=================
Security scanning
=================

PostgreSQL gosu: CVE-2025-68121
=============================

Trivy reports the Go 1.24.6 toolchain embedded in ``usr/local/bin/gosu`` in
the official ``postgres:17-alpine`` image. The finding is in the Go TLS
standard library, not PostgreSQL's SQL engine or an Alpine package. Updating
Alpine packages or CAR's Python dependencies does not replace this static
executable. Even gosu 1.20 is built with Go 1.24.6 upstream.

The `Go advisory <https://pkg.go.dev/vuln/GO-2026-4337>`_ describes incorrect
certificate validation during TLS session resumption after CA pools change.
`gosu's security policy <https://github.com/tianon/gosu/blob/1.20/SECURITY.md>`_
recommends ``govulncheck`` to determine whether a reported Go vulnerability
actually affects the binary. gosu switches user identity and executes a
command; the published source does not invoke TLS.

The PostgreSQL image scan therefore verifies the actual binary before
applying a limited false-positive exception:

* Pull the image and resolve its immutable digest.
* Extract gosu from that image without executing it.
* Check the Go build identity and a readable symbol table containing
  ``main.main``. Fail if any ``crypto/tls`` symbol exists.
* Run Go's official ``govulncheck`` in binary mode. Any detected vulnerability
  or analysis error fails the job; its text output mode preserves failure
  exit codes.
* Scan that same image digest with Trivy. Only CVE-2025-68121 at
  ``usr/local/bin/gosu`` is excepted, only for this image's scan. Other CVEs,
  paths and images remain subject to the normal critical-severity gate.

The exception expires on **18 February 2027**. Remove it when upstream rebuilds
gosu with an unaffected Go toolchain. If symbol extraction or vulnerability
analysis fails, investigate the evidence rather than broadening the exception.

Scan JSON, binary build information, symbol tables and Go vulnerability
analysis output are retained as GitHub Actions artifacts, including on failure.
Trivy's suppressed-finding output is enabled so the decision remains visible.

References
==========

* `gosu 1.20 release <https://github.com/tianon/gosu/releases/tag/1.20>`_
* `Go vulnerability analysis <https://pkg.go.dev/golang.org/x/vuln/cmd/govulncheck>`_
* `Trivy filtering and scoped exceptions <https://trivy.dev/docs/latest/configuration/filtering/>`_
