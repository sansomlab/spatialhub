# SpatialHub documentation

This is the `docs` branch of [SpatialHub](https://github.com/sansomlab/spatialhub). It is used only for documentation.

## Contributing

To contribute to the documentation, set up a local preview as follows:

```bash
# Create a Python virtual environment and install Zensical
uv venv zensical_venv --python=3.12
source zensical_venv/bin/activate
uv pip install zensical

# Clone the repository and switch to the docs branch
git clone https://github.com/sansomlab/spatialhub.git
cd spatialhub
git checkout docs

# Serve a local preview of the documentation
zensical serve
```

The preview is served at <http://localhost:8000>.

If an error reports that the port is already in use, stop the process listening on it and run `zensical serve` again:

```bash
lsof -ti:8000 -sTCP:LISTEN | xargs kill -9
```
## Publishing changes

Once the changes are complete, push them to the `docs` branch. A [GitHub Actions workflow](https://github.com/sansomlab/spatialhub/tree/docs/.github/workflows) then rebuilds and deploys the [documentation site](https://sansomlab.github.io/spatialhub) automatically. No further action is required to rebuild the static pages.