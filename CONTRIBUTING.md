
## Running the tests

The nf-tests use the container of this checkout, not a published one:

```bash
docker build -f docker/Dockerfile -t ghcr.io/mityasmirnov/spiritqc:dev-local .
pytest
nf-test test --profile +docker
```

The image tag of a release is set in one place (`ci/bump_image.sh <tag>`); `pytest` checks that modules, config, schema, Dockerfile, README and the conda pins agree.
