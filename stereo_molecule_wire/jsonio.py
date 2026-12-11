"""Bounded JSON translation for the command-line interface."""
import json
import re

from .model import Graph, WireError
from .wire import CHUNK

LIMIT = 1024 * 1024
TOKEN = re.compile(r'[ \t\r\n]+|"(?:[^"\\\x00-\x1f]++|\\[^\x00-\x1f])*+"|-?[0-9]+|[\[\]{},:]')


def unique_object(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise WireError('json_duplicate_key')
    return result


def read_json(source):
    data = bytearray()
    while chunk := source.read(min(CHUNK, LIMIT+1-len(data))):
        data.extend(chunk)
        if len(data) > LIMIT:
            raise WireError('json_size', LIMIT)
    try:
        text = data.decode('utf-8')
    except UnicodeDecodeError as error:
        raise WireError('json_utf8', error.start) from None
    offset, depth = 0, 0
    while offset < len(text):
        match = TOKEN.match(text, offset)
        if match is None:
            raise WireError('json_token')
        token = match.group()
        first = token[0]
        if first in '[{':
            depth += 1
            if depth > 4:
                raise WireError('json_depth')
        elif first in ']}':
            depth -= 1
            if depth < 0:
                raise WireError('json_syntax')
        elif first in '-0123456789' and len(token.lstrip('-')) > 10:
            raise WireError('json_integer')
        offset = match.end()
    try:
        return json.loads(text, object_pairs_hook=unique_object)
    except json.JSONDecodeError as error:
        raise WireError('json_syntax', len(text[:error.pos].encode('utf-8'))) from None


def read_graph(source):
    value = read_json(source)
    if (not isinstance(value, dict) or value.keys() != {'atoms', 'bonds', 'stereo'}
            or any(not isinstance(array, list) for array in value.values())):
        raise WireError('json_graph')
    return Graph(value['atoms'], value['bonds'], value['stereo'])


def read_mapping(source):
    value = read_json(source)
    if not isinstance(value, list):
        raise WireError('json_mapping')
    return value


def graph_json(graph):
    output = bytearray()
    encoder = json.JSONEncoder(separators=(',', ':'))
    for part in encoder.iterencode({'atoms': graph.atoms, 'bonds': graph.bonds, 'stereo': graph.stereo}):
        if len(output)+len(part)+1 > LIMIT:
            raise WireError('json_size')
        output.extend(part.encode('ascii'))
    output.extend(b'\n')
    return output
