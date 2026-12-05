# Generating H3lioviz Compatible Runs Without Lambda

The processor writes one LZ4-compressed `pv-tim.XXXX.vts` structured grid per
timestep, using raw appended binary data and preserving each field's floating-point
precision. These optimized settings are automatic; no optimization flag is needed.
Install the dependencies below (including `vtk`) in the processing environment.
The ParaView server uses its bundled VTK.

From the repository root, process a new directory containing `tim.*.nc` files:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r scripts/requirements.txt
python scripts/process_output.py /path/to/new-run
```

Output is written to `/path/to/new-run/pv-ready-data-<run_id>/`. The default
downsampling is 8× radius, 2× latitude, and 2× longitude. Add
`--helioweb-objects mars,venus,mercury` if you also want to download planet positions.

Fields are point data at the processed sample coordinates, with x/y/z in AU.
For cell-centered longitudes, values at 0° are interpolated between the last and
first longitude samples; that plane's coordinates and values are copied exactly
to 360°. Each file includes its simulation time as UTC epoch seconds. Coordinates
are stored in every timestep, so files may be larger than the former NetCDF output.
Downsampling must leave at least two radii, two latitudes, and three distinct
longitudes to form a volume.

Reprocess the original `tim.*.nc` files to generate this format. Evolution NetCDF
and JSON files, HelioWeb data, and solar images keep their existing formats.
Existing NetCDF runs still load, and VTS takes precedence if both outputs are in
the same run directory. Run IDs remain unchanged when reprocessing the same input.
The server does no seam blending. Legacy NetCDF runs retain cell-to-point
conversion, but must be reprocessed to VTS to receive the seam fix.
Existing VTS files keep their original encoding until regenerated or transcoded.

From the repository root, run the writer/processor regression checks with
`python -m unittest discover -s tests -p 'test_structured_grid.py'` in the processing
environment. To check the server with real runs, use
`pvpython tests/check_paraview_pipeline.py <vts-run-directory> --legacy-run <netcdf-run-directory>`.
The VTS fixture needs at least two timesteps with changing density. Add `--app`
inside the server environment to also check rendering and RPCs; this requires the
normal `/pvw/server/assets` directory. Use `--alternate-run <run-directory>` to
also check switching animation and satellites to a different date range.

| Instructions | Commands | Example |
|---|---|---|
|Enter the scripts/ directory|`cd scripts` |
|Create a Python3.12 environment to install dependencies (works with 3.9 as well)|`python3.12 -m venv venv`|
|Activate the Python environment|`source venv/bin/activate`|
|Install needed dependencies|`pip3 install -r requirements.txt`|
|Process the data by calling `process_output.py` with the path to the directory which contains all the data files. **If you are processing SWPC data** (a run whose `project` attribute starts with `a8b1`) the final directory must match the following regex for run_id to be correctly identified as run_id is identified from the path. Otherwise the first 8 hex characters of a SHA-256 hash of the metadata will be used for the run_id. Regex for SWPC `^.*wsa_enlil_\d{5}\.\d*\.dbqs0`. **Note that the downsampling is configured by default** (8x radius, 2x latitude, and 2x longitude downsample) and you do not need to pass any flags. If you would like to create custom downsamples, you can run `python3 process_output.py -h` to find the appropriate flags.|`python3 process_output.py <path_to_nc_files>`|`python3 process_output.py ~/wsa_enlil_57671.77346046.dbqs01/`|
|Verify the processing was successful by looking for <path_to_nc_files>/pv-ready-data-<run_id>||`ls ~/wsa_enlil_57671.77346046.dbqs01/pv-ready-data-57671/`|
|Upload the run data to the appropriate s3 path. The example uses the aws CLI, but quicker copies of large number of files can be achieved with an open source tool called [s5cmd](https://github.com/peak/s5cmd) which parallelizes uploads.|`aws s3 sync <path_to_nc_files>/pv-ready-data-<run_id>/ s3://h3lioviz.<domain>/data/h3lioviz/pv-ready-data-<run_id>`|`aws s3 sync ~/wsa_enlil_57671.77346046.dbqs01/pv-ready-data-57671 s3://h3lioviz.bryandev.swx-trec.com/data/h3lioviz/pv-ready-data-57671`|
|`process_output.py` also writes `pv-tim.series` into the run folder (the index of time files and times the ParaView server reads instead of opening every file), and the sync above uploads it with them. A run processed by an earlier `process_output.py` has none, so re-uploading one that way keeps the index already in S3, and the server then shows that index's old times as the run's dates; build or replace it with the swxtrec-cdk backfill, from a checkout after `pip install -e ".[test,vader]"`, with the same AWS credentials.|`python -m swxtrec_cdk.h3lioviz.backfill_series --bucket h3lioviz.<domain> --run <run_id> --apply --force`|`python -m swxtrec_cdk.h3lioviz.backfill_series --bucket h3lioviz.bryandev.swx-trec.com --run 57671 --apply --force`|
# Getting the New Run Populated into Dynamo DB
| Instructions | Commands | Example |
|---|---|---|
|With AWS credentials for the account that holds the run bucket, invoke the sync metadata Lambda deployed by swxtrec-cdk. This will add any runs found in S3 (a run is found by its `data/h3lioviz/pv-ready-data-<run_id>/metadata.json`, which `process_output.py` writes into the run folder) that haven't had their metadata populated into the Dynamo DB table and will also remove any entries in Dynamo DB that do not have an associated metadata.json in S3. The CLI waits only 60 s by default and the sync can run up to 360 s, hence `--cli-read-timeout 400`; `<region>` is the region the stack is deployed in (us-east-1 for SWx-TREC). (The `/h3lioviz/metadata/syncMetadata` route on the paraview ec2 cannot do this: the deployed container has no TABLE_NAME and the ec2 role has no Dynamo DB access.)|`aws lambda invoke --cli-read-timeout 400 --region <region> --function-name h3liovizSyncMetadata-LambdaConstruct out.json`|
|`out.json` should contain `null`. An error message there means the sync failed. Errors for a single run are only written to the Lambda's CloudWatch log, so `null` does not guarantee every run was added.|
|(Optional) Validate that all the runs in S3 that have a metadata.json file have entries in the dynamodb table and vice versa|
|The run should now be available in the ParaView web application upon refreshing the page|
