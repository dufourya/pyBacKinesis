#!/usr/bin/env python

import json
import os
import tomllib

DEFAULT_CONFIG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "config.toml")

_DEFAULT_SIMULATION = {
    "cells": 10,
    "time": 500.0,
    "dt": 0.01,
    "sample_dt": 1.0,
    "world": "ThreadmillExponential",
    "lineage": "NoEvolution",
    "output": "OutputData.p",
    "seed": None,
}

_DEFAULT_ANIMATION = {
    "cells": 1000,
    "dt": 0.01,
    "frame_period": 10,
    "world": "ThreadmillExponential",
    "lineage": "SimpleEvolution",
    "seed": None,
}

_OVERRIDE_SECTIONS = ("CellMind", "CellBody", "World", "Lineage")


def _merge_section(target, incoming):
    for key, val in incoming.items():
        if isinstance(val, dict) and isinstance(target.get(key), dict):
            _merge_section(target[key], val)
        else:
            target[key] = val


def parse_json(json_files):
    dict_parameters = {k: None for k in _OVERRIDE_SECTIONS}
    if json_files:
        print('Imported override parameters from files:')
        for json_file_name in json_files:
            with open(json_file_name) as json_file:
                dict_parameters.update(json.load(json_file))
            print("\t" + json_file_name)
    return Parameters(dict_parameters)


def load_config(config_files=None, default_toml=DEFAULT_CONFIG_PATH):
    """Load run settings and override sections from config.toml and optional extra .toml/.json files."""
    merged = {
        "simulation": dict(_DEFAULT_SIMULATION),
        "animation": dict(_DEFAULT_ANIMATION),
        "CellMind": {},
        "CellBody": {},
        "World": {},
        "Lineage": {},
    }

    files = list(config_files) if config_files else []
    has_explicit_toml = any(f.endswith(".toml") for f in files)
    sources = []
    if not has_explicit_toml and default_toml and os.path.exists(default_toml):
        sources.append(default_toml)
    sources.extend(files)

    if sources:
        print("Loaded configuration from:")
    for path in sources:
        if path.endswith(".toml"):
            with open(path, "rb") as f:
                data = tomllib.load(f)
        else:
            with open(path, "r") as f:
                data = json.load(f)
        for section, val in data.items():
            if section in merged and isinstance(val, dict):
                _merge_section(merged[section], val)
            else:
                merged[section] = val
        print("\t" + path)

    for section in _OVERRIDE_SECTIONS:
        if not merged[section]:
            merged[section] = None

    return Parameters(merged)


class Parameters:
    def __init__(self, in_dict: dict):
        assert isinstance(in_dict, dict)
        for key, val in in_dict.items():
            if isinstance(val, (list, tuple)):
                setattr(self, key, [Parameters(x) if isinstance(x, dict) else x for x in val])
            else:
                setattr(self, key, Parameters(val) if isinstance(val, dict) else val)
