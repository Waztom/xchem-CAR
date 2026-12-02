================
Local Deployment
================

This guide walks through setting up CAR for local development using
the VS Code devcontainer.

.. contents:: On this page
   :local:
   :depth: 2

Prerequisites
-------------

- **Docker Desktop** (Windows / macOS) or **Docker Engine** (Linux)
- **Docker Compose** (Linux only — bundled with Docker Desktop on
  Windows / macOS)
- **Visual Studio Code** with the **Remote - Containers** extension
- **git-crypt** — for decrypting secrets
- *Optional:* **WSL 2** (Windows users)

Windows / WSL 2 Setup
^^^^^^^^^^^^^^^^^^^^^

If you are on Windows, install WSL 2 first:

- `WSL 2 installation guide <https://docs.microsoft.com/en-gb/windows/wsl/install-win10>`_
- Enable WSL integration in Docker Desktop → Settings → Resources →
  WSL Integration

Install the **Remote - WSL** extension in VS Code.

Clone the Repository
--------------------

.. code-block:: bash

   sudo apt install git          # if git is not installed
   cd ~
   git clone https://github.com/Waztom/xchem-CAR.git

Unlock Secrets
--------------

CAR uses `git-crypt <https://github.com/AGWA/git-crypt>`_ to encrypt
environment variables and API keys.  Obtain the ``crypt-key`` file from
the project maintainer.

.. code-block:: bash

   # Install git-crypt
   sudo apt-get update && sudo apt-get install git-crypt   # Debian/Ubuntu
   brew install git-crypt                                  # macOS

   # Unlock
   cd xchem-CAR
   git-crypt unlock /path/to/crypt-key

Open in Devcontainer
--------------------

1. Open the repository folder in VS Code.
2. Press **Ctrl+Shift+P** → **Remote-Containers: Open Folder in
   Container**.
3. Select the repository root and click **Open**.
4. Wait for the container to build (first time takes a few minutes).

The image uses Python 3.15 and creates an isolated ``/opt/venv`` during its
build. Python packages, including RDKit and psycopg2, are installed there with
pip; no host Python installation or manual venv activation is needed.
``python``, ``python3``, ``pip`` and ``celery`` use that environment by
default. The venv is outside ``/container`` so the workspace mount does not
hide it.

After changing the development Dockerfile or Python/Node runtime dependencies,
run **Dev Containers: Rebuild Container**.
If VS Code retains an older interpreter selection, choose
``/opt/venv/bin/python`` with **Python: Select Interpreter**.

Update an Existing Development Checkout
---------------------------------------

The devcontainer mounts your checkout at ``/container``. The project-navigation
and reaction-editor update requires migration ``0014_reaction_is_control``.
It adds a control-label field, defaulting to false for existing reactions.
No new dependencies or image rebuild are required for this update. Pending
earlier migrations, including ``0013_opentrons_configuration``, are applied
automatically by the migration command below.

1. Let active uploads and protocol-generation tasks finish. Stop the Django
   and Vite terminals with **Ctrl+C**, and stop Celery gracefully with **Ctrl+C**
   once. Leave PostgreSQL and the other container services running.
2. In the checkout used by your devcontainer, check for local changes before
   switching branches. Commit your own changes before proceeding if the first
   command reports any. Confirm that ``origin`` points to your personal copy.

   .. code-block:: bash

      cd /container
      git status --short
      git remote -v
      git fetch origin
      git switch master
      git pull --ff-only origin master

3. Apply migrations before restarting the application processes:

   .. code-block:: bash

      cd /container/src
      python3 manage.py migrate --plan
      python3 manage.py migrate --noinput
      python3 manage.py showmigrations backend

   Confirm that ``0014_reaction_is_control`` is marked ``[X]``.

4. Start Django and Celery in separate devcontainer terminals:

   .. code-block:: bash

      cd /container/src
      python3 manage.py runserver 0.0.0.0:8000

   .. code-block:: bash

      cd /container/src
      celery -A CAR worker -l info

5. Start Vite in another devcontainer terminal:

   .. code-block:: bash

      cd /container/src/frontend
      npm run dev -- --host 0.0.0.0

6. In VS Code's **Ports** panel, forward container port 8000 to local port
   8000 and container port 3000 to local port 3000. Open
   ``http://localhost:3000`` and hard-refresh the page. Open **Projects**, select
   a batch and check its **Reactions** and **Protocol files** tabs. Batch-wide
   settings are in **Show table summary, actions and filters**. The **Control**
   toggle is metadata only; it does not alter
   reagent additions or protocol generation.

These commands retain the existing database and media files. Do not use
``docker compose down -v`` during an update: it removes named data volumes.

Launch Services
---------------

Open **three** integrated terminals inside the devcontainer:

**Terminal 1 — Backend:**

.. code-block:: bash

   cd /container/.devcontainer/
   chown -R root launch-backend.sh launch-frontend.sh
   ./launch-backend.sh
   ./launch-frontend.sh

**Terminal 2 — Django server:**

.. code-block:: bash

   cd /container/src/
   python3 manage.py runserver

**Terminal 3 — Celery worker** (required for file uploads and protocol
generation):

.. code-block:: bash

   cd /container/src/
   celery -A CAR worker -l info

**Terminal 4** *(optional)* **— Vite dev server:**

.. code-block:: bash

   cd /container/src/frontend/
   npm run dev

Access Points
^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1

   * - Service
     - URL
   * - Frontend
     - http://127.0.0.1:3000/
   * - Django REST API
     - http://127.0.0.1:8000/

On subsequent launches only the Django server and Celery worker are
needed — migrations and ``npm install`` do not need to be re-run unless
models or packages have changed.

Model Migrations
^^^^^^^^^^^^^^^^

If Django models change:

.. code-block:: bash

   cd /container/src/
   python3 manage.py makemigrations
   python3 manage.py migrate

Or re-run ``launch-backend.sh``.

Docker Compose (Production)
---------------------------

For standalone deployment without a devcontainer:

.. code-block:: bash

   cd /container/src/
   docker-compose up --build

This starts five services:

.. list-table::
   :header-rows: 1

   * - Service
     - Image
     - Purpose
   * - **app**
     - ``Dockerfile.prod``
     - Django + Vite production build; port 8000
   * - **db**
     - ``postgres:17-alpine``
     - PostgreSQL database
   * - **redis**
     - ``redis:alpine``
     - Celery result backend
   * - **celery**
     - ``Dockerfile.prod``
     - Celery worker
   * - **rabbit**
     - ``rabbitmq:alpine``
     - Celery message broker (AMQP)

Persistent data is stored in a ``pgdata`` Docker volume.

PostgreSQL 10 to 17
^^^^^^^^^^^^^^^^^^^

For step-by-step **development-container** instructions, see the README's
`PostgreSQL 10 to 17 guide
<https://github.com/Waztom/xchem-CAR/blob/master/README.md#postgresql-10-to-17>`_.
Choose either a fresh PG17 database (leaving the old volume untouched) or a
PG10 dump and PG17 restore to retain existing records. Follow that guide
**before launching services or running Django migrations** if migrating data;
the restore requires a target without CAR tables. These steps do not migrate
production or Kubernetes databases.

The devcontainer, standalone Compose and Kubernetes configurations use
PostgreSQL 17. The devcontainer uses a separate ``pgdata17`` volume; its
previous ``pgdata`` volume is not removed or automatically migrated.
A PostgreSQL 10 data directory, Docker volume or Kubernetes
persistent volume cannot be opened directly by PostgreSQL 17. Changing the
image does not migrate the volume, and the database service will fail to
start if it is pointed at the old data. Before applying the Kubernetes
manifests, migrate the database or use a separate, empty persistent volume.
Keep the old volume separately if its data may be needed. The devcontainer
and standalone Compose projects can have different volumes.

To retain an existing database, start its original volume with PostgreSQL
10 and migrate it using a logical dump and restore, or use PostgreSQL's
``pg_upgrade``. Existing plain SQL dumps can generally be loaded into a
new PostgreSQL 17 database with ``psql``; custom or directory-format
``pg_dump`` archives require ``pg_restore``. Restore into an appropriate
empty database, using the PostgreSQL 17 client tools. Database roles,
extensions and ownership may need to be created or adjusted separately.
Review restore errors and test the application and its migrations afterwards;
SQL, extensions or application behavior can change between major releases.
Logical dumps are not the same as copies of the PostgreSQL data directory.

See the PostgreSQL documentation for `major-version upgrades
<https://www.postgresql.org/docs/17/upgrading.html>`_ and
`restoring dumps <https://www.postgresql.org/docs/17/backup-dump.html>`_.
The Kubernetes Django and Celery deployments pull ``waztom/car:latest``;
rebuild and publish the image from ``src/Dockerfile.prod`` and roll out the
deployments to use its Python 3.15/venv runtime on Debian 13 (Trixie) and Node 24
frontend build.

The production image deliberately excludes pip and ensurepip, including pip's
vendored dependencies. To change Python dependencies, update
``src/requirements.txt`` and rebuild the image rather than installing packages
inside a running container. The development container uses the same Python
3.15.2 / Debian 13 (Trixie) base as production, but retains pip and development
tools. After updating, use VS Code's **Dev Containers: Rebuild Container**
command to apply the new development image; PostgreSQL data in the existing
named volume is retained.

Vulnerability scans
^^^^^^^^^^^^^^^^^^^

On a staging or master push, CI builds and scans the candidate app image
with Trivy after the unit and Django tests pass. Staging does not publish an
image; on master, CI pushes the same image only after its scan passes.
A separate workflow scans the frontend lockfile and the
published app, PostgreSQL, Redis and RabbitMQ image tags on pushes, pull
requests and every Monday at 03:17 UTC; it can also be run manually from
GitHub Actions. Only critical vulnerability findings, including those without
a fix, fail the relevant check. Results are shown in the Actions logs.
The candidate scan also uploads a ``trivy-candidate-image`` JSON artifact,
including on scan failure, to identify affected package paths and versions.
CI pulls the current base image and rebuilds the production stage without
cached layers so available Debian security updates are applied on each build.
Runtime import smoke tests run before the candidate scan.

The scheduled image scans check the current registry tags, not images
already running in a cluster. Compare the running image digests with those
tags and rescan deployed digests when they differ.

Troubleshooting
^^^^^^^^^^^^^^^

**Permission denied on WSL 2:**

If ``npm run dev`` or environment variable access fails after switching
branches:

.. code-block:: bash

   # Run this OUTSIDE the devcontainer, in your WSL terminal
   sudo chown -R $(whoami) /path/to/xchem-CAR
