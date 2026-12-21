# Setting up Conda environments

Read this when: a new machine or cluster needs the controller and the tool environments, a lab
wants several people to share one set of environments, downloads from Conda are slow (for
example in mainland China), or someone suggests copying a Conda folder.

You need: shell access to the machine, a Conda at least as new as [environment specs](../../../workflow/envs/README.md)
say (`conda --version`), and the paths
the site card or the user gives for the controller prefix and the shared environment prefix.

## How environments are declared

| Piece | File | Says |
|---|---|---|
| Controller (runs Snakemake and `pipeline.py`) | `workflow/envs/controller.yaml` + `controller-pip-constraints.txt` | Python, Snakemake, plugins |
| One environment per tool | `modules/MODULE/envs/NAME.yaml` or `workflow/envs/NAME.yaml` for shared environments | The tool and its version |
| The exact packages of that environment | `NAME.linux-64.pin.txt` alongside its YAML (when present) | Every package URL and MD5 |

Snakemake builds each tool environment itself. With a pin file it installs exactly those packages
(no solving, identical everywhere); without one it solves the YAML. Nobody activates tool
environments by hand. Each run records the packages it actually used.

## Steps for one lab on one cluster

1. Create the controller once, in a shared, read-only place (commands: [environment specs](../../../workflow/envs/README.md)).
   Everyone activates it before running `pipeline.py`. In a script or over SSH, where `conda activate` is
   not set up, use these lines:

   ```bash
   eval "$(/share/virostack/controller/bin/conda shell.bash hook)"
   conda activate /share/virostack/controller
   which python    # must print /share/virostack/controller/bin/python
   ```

   Do not put `controller/bin` in front of `PATH` instead. With another Conda environment active, as many
   clusters do at login, the tool environments then start the controller's Python, and packages that are
   installed look missing (`ENV001`).
2. Build the tool environments once into a shared prefix:

   ```bash
   python scripts/pipeline.py prepare --config CONFIG --execute --conda-prefix /share/virostack/envs
   ```

3. Everyone passes the same prefix: `run --config CONFIG --conda-prefix /share/virostack/envs`.
   Snakemake names each environment folder from its YAML, pin file and the prefix path, so the
   same checkout version finds the same folders. Use exactly the same path (no symlinked variant).
4. Make the prefix read-only for others; only the person who runs `prepare` writes to it.

Copying a Conda folder to a different path breaks it (programs inside contain absolute paths),
and Snakemake treats it as a different environment anyway. Share the path instead.

## Another cluster or another lab

The pin files make it reproducible without copying anything: `prepare --execute` on the new
machine installs the same packages. Without pin files it solves the YAML, which can pick newer
builds; the run record (`RUN/provenance/run.json`) lists the exact packages either way.

## Slow downloads (mainland China)

1. Use a mirror for the channels in `~/.condarc` (show the user the change and ask before editing their config files) (example: Tsinghua TUNA; BFSU and USTC work the same way):

   ```yaml
   channels: [conda-forge, bioconda]
   custom_channels:
     conda-forge: https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud
     bioconda: https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud
   ```

   For pip: `pip config set global.index-url https://pypi.tuna.tsinghua.edu.cn/simple`.
2. Pin files contain full `conda.anaconda.org` URLs; whether a mirror setting redirects them is
   not verified here. If they are slow, build once where the network is good and share the prefix.
3. A machine with no internet: on a connected machine with the same OS and path layout, build the
   environments, then move them with `conda-pack` (unpack, then run `conda-unpack`). Ask the user first.

## Behind a proxy or without direct access

Not tested in this project; these are Conda's own settings. If the site reaches the internet only
through a proxy, set `proxy_servers` in `~/.condarc` (see the Conda documentation) or the
`http_proxy` and `https_proxy` environment variables for the shell that runs `prepare`. If the site
has an internal package mirror, point `channels` or `custom_channels` at it as in the mirror example
above. With no internet at all, use the `conda-pack` route above. Ask the user which applies; never
guess a proxy address.

## Maintainers: locking environments

After a verification run, write the pin files from the environments it used:

```bash
python scripts/pipeline.py envs lock --conda-prefix /share/virostack/envs
python scripts/pipeline.py envs status
```

Commit the pin files and note it in `CHANGELOG.md`. Locking changes the code release, so new runs
build new environment folders; finished runs keep theirs.
