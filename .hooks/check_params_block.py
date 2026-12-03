#!/usr/bin/env python3
"""Check that every pipeline parameter in nextflow_schema.json is declared in the params
block of main.nf, with a type matching the schema.

Nextflow gives a parameter that is not declared in the block the raw command line value,
a String, so `--some_flag false` would be truthy in the pipeline code.
"""

import json
import re
import sys

# Parameters read only by the config files, which are evaluated before main.nf
CONFIG_ONLY = {
    "config_profile_contact",
    "config_profile_description",
    "config_profile_name",
    "config_profile_url",
    "custom_config_base",
    "custom_config_version",
    "igenomes_ignore",
    "pipelines_testdata_base_path",
    "trace_report_suffix",
}

SCHEMA_TYPES = {
    "boolean": "Boolean",
    "integer": "Integer",
    "number": "Float",
    "string": "String",
}


def main():
    with open("nextflow_schema.json") as fh:
        schema = json.load(fh)
    schema_params = {}
    for group in schema.get("$defs", {}).values():
        schema_params.update(group.get("properties", {}))
    schema_params.update(schema.get("properties", {}))

    with open("main.nf") as fh:
        block = re.search(r"^params \{\n(.*?)^\}", fh.read(), re.S | re.M)
    if not block:
        sys.exit("main.nf: no params block found")
    declared = dict(re.findall(r"^\s+(\w+)\s*:\s*(\w+)", block.group(1), re.M))

    errors = []
    for name, spec in sorted(schema_params.items()):
        if name in CONFIG_ONLY:
            continue
        if name not in declared:
            errors.append(f"'{name}' is in nextflow_schema.json but not in the params block of main.nf")
            continue
        schema_types = spec.get("type", [])
        schema_types = schema_types if isinstance(schema_types, list) else [schema_types]
        expected = {SCHEMA_TYPES[t] for t in schema_types if t in SCHEMA_TYPES}
        if expected and declared[name] not in expected:
            errors.append(f"'{name}' is declared as {declared[name]} in main.nf, but is {' or '.join(schema_types)} in nextflow_schema.json")
    for name in sorted(set(declared) - set(schema_params)):
        errors.append(f"'{name}' is in the params block of main.nf but not in nextflow_schema.json")

    for error in errors:
        print(error, file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
