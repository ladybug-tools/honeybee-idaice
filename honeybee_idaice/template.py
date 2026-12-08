"""Utilities for reading and merging template IDM files."""
import pathlib
import shutil
from typing import Dict, List, Optional, Tuple


def _strip_quotes(val: str) -> str:
    """Remove surrounding double quotes from an IDM string token if present."""
    if len(val) >= 2 and val[0] == '"' and val[-1] == '"':
        return val[1:-1]
    return val


def parse_idm_blocks(text: str) -> List[Tuple[str, str]]:
    """Parse an IDM text into top-level blocks while preserving comments and whitespace.

    Each block is a tuple of ``(kind, content)`` where ``kind`` is one of
    ``'ws'``, ``'comment'``, ``'expr'``, or ``'other'``.
    """
    if text.startswith('\ufeff'):
        text = text[1:]
    n = len(text)
    i = 0
    blocks: List[Tuple[str, str]] = []
    while i < n:
        if text[i].isspace():
            j = i
            while j < n and text[j].isspace():
                j += 1
            blocks.append(('ws', text[i:j]))
            i = j
            continue
        if text[i] == ';':
            j = text.find('\n', i)
            j = n if j == -1 else j + 1
            blocks.append(('comment', text[i:j]))
            i = j
            continue
        if text[i] == '(':
            start = i
            depth = 0
            in_str = False
            in_pipe = False
            esc = False
            while i < n:
                ch = text[i]
                if esc:
                    esc = False
                elif ch == '\\':
                    esc = True
                elif in_str:
                    if ch == '"':
                        in_str = False
                elif in_pipe:
                    if ch == '|':
                        in_pipe = False
                else:
                    if ch == '"':
                        in_str = True
                    elif ch == '|':
                        in_pipe = True
                    elif ch == ';':
                        nl = text.find('\n', i)
                        i = n if nl == -1 else nl
                        continue
                    elif ch == '(':
                        depth += 1
                    elif ch == ')':
                        depth -= 1
                        if depth == 0:
                            i += 1
                            break
                i += 1
            if depth != 0:
                raise ValueError(
                    f'Unbalanced parentheses in IDM starting at index {start}.'
                )
            blocks.append(('expr', text[start:i]))
            continue
        j = i
        while j < n and not text[j].isspace() and text[j] not in '();':
            j += 1
        blocks.append(('other', text[i:j]))
        i = j
    return blocks


def _tokenize_list(list_str: str) -> List[Tuple[str, int, int]]:
    """Return top-level tokens ``(token, start, end)`` inside a ``(...)`` expression."""
    tokens: List[Tuple[str, int, int]] = []
    k = 1
    hn = len(list_str) - 1
    while k < hn:
        if list_str[k].isspace():
            k += 1
            continue
        if list_str[k] == ';':
            nl = list_str.find('\n', k, hn)
            k = hn if nl == -1 else nl + 1
            continue
        if list_str[k] == '"':
            s = k
            k += 1
            esc = False
            while k < hn:
                if esc:
                    esc = False
                elif list_str[k] == '\\':
                    esc = True
                elif list_str[k] == '"':
                    k += 1
                    break
                k += 1
            tokens.append((list_str[s:k], s, k))
        elif list_str[k] == '|':
            s = k
            k += 1
            esc = False
            while k < hn:
                if esc:
                    esc = False
                elif list_str[k] == '\\':
                    esc = True
                elif list_str[k] == '|':
                    k += 1
                    break
                k += 1
            tokens.append((list_str[s:k], s, k))
        elif list_str[k] in '(#':
            s = k
            if list_str[k] == '#':
                k += 1
                while k < hn and list_str[k].isdigit():
                    k += 1
                if k < hn and list_str[k].isalpha():
                    k += 1
            if k < hn and list_str[k] == '(':
                depth = 0
                in_str = False
                in_pipe = False
                esc = False
                while k < hn:
                    ch = list_str[k]
                    if esc:
                        esc = False
                    elif ch == '\\':
                        esc = True
                    elif in_str:
                        if ch == '"':
                            in_str = False
                    elif in_pipe:
                        if ch == '|':
                            in_pipe = False
                    else:
                        if ch == '"':
                            in_str = True
                        elif ch == '|':
                            in_pipe = True
                        elif ch == ';':
                            nl = list_str.find('\n', k, hn)
                            k = hn if nl == -1 else nl
                            continue
                        elif ch == '(':
                            depth += 1
                        elif ch == ')':
                            depth -= 1
                            if depth == 0:
                                k += 1
                                break
                    k += 1
            else:
                while k < hn and not list_str[k].isspace() and list_str[k] not in '()':
                    k += 1
            tokens.append((list_str[s:k], s, k))
        else:
            s = k
            while k < hn and not list_str[k].isspace() and list_str[k] not in '()':
                k += 1
            tokens.append((list_str[s:k], s, k))
    return tokens


def _split_compound_expr(expr_str: str) -> Tuple[bool, str, List[Tuple[str, str]]]:
    """Split an IDM expression into ``(is_compound, header_str, inner_blocks)``."""
    inner = expr_str[1:-1]
    inner_blocks = parse_idm_blocks(inner)
    first_expr_idx = None
    for idx, (kind, _) in enumerate(inner_blocks):
        if kind == 'expr':
            first_expr_idx = idx
            break
    # Check if the very first non-ws/non-comment token inside '(' is '('
    i = 1
    n = len(expr_str) - 1
    while i < n and expr_str[i].isspace():
        i += 1
    is_compound = (i < n and expr_str[i] == '(' and first_expr_idx is not None)
    if is_compound:
        header_str = inner_blocks[first_expr_idx][1]
        return True, header_str, inner_blocks
    return False, expr_str, inner_blocks


def get_expr_info(expr_str: str) -> Tuple[Optional[str], Optional[str]]:
    """Return ``(tag, name)`` for a top-level or child IDM expression."""
    _, header_str, _ = _split_compound_expr(expr_str)
    tokens = _tokenize_list(header_str)
    tag = tokens[0][0] if tokens else None
    name = None
    for idx, (tok, _, _) in enumerate(tokens):
        if tok == ':N' and idx + 1 < len(tokens):
            name = _strip_quotes(tokens[idx + 1][0])
            break
    return tag, name


def _set_kw_value(list_str: str, keyword: str, new_value: str) -> str:
    """Replace or insert ``keyword new_value`` inside a simple ``(...)`` list."""
    tokens = _tokenize_list(list_str)
    for idx, (tok, _, _) in enumerate(tokens):
        if tok == keyword and idx + 1 < len(tokens):
            _, s, e = tokens[idx + 1]
            return f'{list_str[:s]}{new_value}{list_str[e:]}'
    # Insert before closing ')'
    return f'{list_str[:-1]} {keyword} {new_value})'


def _update_compound_header(expr_str: str, updates: Dict[str, str]) -> str:
    """Update keyword values on the header of a simple or compound expression."""
    is_compound, header_str, inner_blocks = _split_compound_expr(expr_str)
    new_header = header_str
    for kw, val in updates.items():
        new_header = _set_kw_value(new_header, kw, val)
    if not is_compound:
        return new_header
    replaced = False
    out_parts = ['(']
    for kind, content in inner_blocks:
        if not replaced and kind == 'expr':
            out_parts.append(new_header)
            replaced = True
        else:
            out_parts.append(content)
    out_parts.append(')')
    return ''.join(out_parts)


def _merge_compound_children(
    parent_expr: str,
    new_children: List[str],
    replace_tags: Optional[Tuple[str, ...]] = None,
) -> str:
    """Merge child expressions into a compound expression, replacing matching ``:N``."""
    is_compound, header_str, inner_blocks = _split_compound_expr(parent_expr)
    if not is_compound:
        # Upgrade simple empty aggregate e.g. (AGGREGATE :N ARCDATA) -> ((AGGREGATE ...) ...)
        inner_body = '\n'.join(f'  {c.strip()}' for c in new_children)
        return f'({header_str}\n{inner_body})'

    new_by_key: Dict[Tuple[Optional[str], Optional[str]], str] = {}
    new_order: List[Tuple[Optional[str], Optional[str]]] = []
    for child in new_children:
        tag, name = get_expr_info(child)
        key = (tag, name)
        if key not in new_by_key:
            new_order.append(key)
        new_by_key[key] = child.strip()

    handled = set()
    out_blocks: List[Tuple[str, str]] = []
    seen_header = False
    for kind, content in inner_blocks:
        if not seen_header:
            out_blocks.append((kind, content))
            if kind == 'expr':
                seen_header = True
            continue
        if kind == 'expr':
            tag, name = get_expr_info(content)
            key = (tag, name)
            if key in new_by_key and (replace_tags is None or tag in replace_tags):
                out_blocks.append(('expr', new_by_key[key]))
                handled.add(key)
                continue
        out_blocks.append((kind, content))

    # Trim trailing whitespace inside parent_expr, append remaining children, close ')'
    while out_blocks and out_blocks[-1][0] == 'ws':
        out_blocks.pop()
    for key in new_order:
        if key not in handled:
            out_blocks.append(('ws', '\n  '))
            out_blocks.append(('expr', new_by_key[key]))

    return '(' + ''.join(c for _, c in out_blocks) + ')'


def _update_site_object(
    site_expr: str,
    north_angle: Optional[float],
    shade_exprs: List[str],
) -> str:
    """Update ORIENTATION (if provided) and merge shades into SITE-OBJECT."""
    is_compound, _, inner_blocks = _split_compound_expr(site_expr)
    if not is_compound:
        return site_expr

    out_blocks: List[Tuple[str, str]] = []
    seen_header = False
    found_orientation = False
    found_arcdata = False

    for kind, content in inner_blocks:
        if not seen_header:
            out_blocks.append((kind, content))
            if kind == 'expr':
                seen_header = True
            continue
        if kind == 'expr':
            tag, name = get_expr_info(content)
            if tag == ':PAR' and name == 'ORIENTATION' and north_angle is not None:
                content = _set_kw_value(content, ':V', str(north_angle))
                found_orientation = True
            elif tag == 'AGGREGATE' and name == 'ARCDATA' and shade_exprs:
                content = _merge_compound_children(
                    content, shade_exprs, replace_tags=('AGGREGATE-VTK',)
                )
                found_arcdata = True
        out_blocks.append((kind, content))

    while out_blocks and out_blocks[-1][0] == 'ws':
        out_blocks.pop()

    if north_angle is not None and not found_orientation:
        out_blocks.append(('ws', '\n '))
        out_blocks.append(('expr', f'(:PAR :N ORIENTATION :V {north_angle})'))

    if shade_exprs and not found_arcdata:
        shades_body = '\n'.join(f'  {s.strip()}' for s in shade_exprs)
        arcdata = f'((AGGREGATE :N ARCDATA)\n{shades_body})'
        out_blocks.append(('ws', '\n '))
        out_blocks.append(('expr', arcdata))

    return '(' + ''.join(c for _, c in out_blocks) + ')'


def _update_source_file(source_expr: str, prn_path: str, start_air: str) -> str:
    """Update DOCUMENT-PATH, SF, and TAIR on a CLIMATE-FILE SOURCE-FILE expression."""
    tokens = _tokenize_list(_split_compound_expr(source_expr)[1])
    updates = {':DOCUMENT-PATH': f'"{prn_path}"'}
    if any(tok == ':SF' for tok, _, _ in tokens):
        updates[':SF'] = f'"{prn_path}"'
    updated = _update_compound_header(source_expr, updates)

    is_compound, _, inner_blocks = _split_compound_expr(updated)
    if not is_compound:
        return updated

    out_blocks: List[Tuple[str, str]] = []
    seen_header = False
    for kind, content in inner_blocks:
        if not seen_header:
            out_blocks.append((kind, content))
            if kind == 'expr':
                seen_header = True
            continue
        if kind == 'expr':
            tag, name = get_expr_info(content)
            if tag == ':VAR' and name == 'TAIR':
                content = _set_kw_value(content, ':V', str(start_air))
        out_blocks.append((kind, content))

    return '(' + ''.join(c for _, c in out_blocks) + ')'


def find_template_root(extracted_dir: pathlib.Path, template_path: pathlib.Path) -> Tuple[pathlib.Path, pathlib.Path]:
    """Locate the root building ``.idm`` file and subfolder in an extracted template."""
    root_idms = [
        p for p in extracted_dir.iterdir()
        if p.is_file() and p.suffix.lower() == '.idm'
    ]
    if not root_idms:
        raise ValueError(
            f'Template IDM "{template_path}" does not contain a root .idm file.'
        )
    if len(root_idms) == 1:
        tpl_bldg_file = root_idms[0]
    else:
        matching = [
            p for p in root_idms
            if extracted_dir.joinpath(p.stem).is_dir() or p.stem == template_path.stem
        ]
        tpl_bldg_file = matching[0] if matching else root_idms[0]
    tpl_sub_folder = extracted_dir.joinpath(tpl_bldg_file.stem)
    return tpl_bldg_file, tpl_sub_folder


def copy_template_subfolder(
    tpl_sub_folder: pathlib.Path,
    bldg_folder: pathlib.Path,
    tpl_name: str,
    bldg_name: str,
):
    """Copy all files and directories from the template's subfolder to ``bldg_folder``."""
    if not tpl_sub_folder.is_dir():
        return
    old_footer_prefix = f';[end of {tpl_name}\\'
    new_footer_prefix = f';[end of {bldg_name}\\'

    for src in tpl_sub_folder.rglob('*'):
        rel = src.relative_to(tpl_sub_folder)
        dst = bldg_folder.joinpath(rel)
        if src.is_dir():
            dst.mkdir(parents=True, exist_ok=True)
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.suffix.lower() in ('.idm', '.idc'):
            text = src.read_text(encoding='utf-8-sig')
            if tpl_name != bldg_name and old_footer_prefix in text:
                text = text.replace(old_footer_prefix, new_footer_prefix)
            dst.write_text(text, encoding='utf-8')
        else:
            shutil.copy2(src, dst)


def merge_template_building_idm(
    tpl_bldg_file: pathlib.Path,
    bldg_name: str,
    version: str,
    climate_header: str,
    city: str,
    has_location: bool,
    has_epw: bool,
    prn_path: str,
    start_air: str,
    north_angle: Optional[float],
    shades_idm: str,
    shade_meshes_idm: str,
    sections_idm: str,
    zone_names: List[str],
) -> str:
    """Merge Honeybee model data into the building ``.idm`` file from a template."""
    raw_text = tpl_bldg_file.read_text(encoding='utf-8-sig')
    blocks = parse_idm_blocks(raw_text)

    # Parse generated climate_header into LOCATION and CLIMATE-DEF blocks
    climate_exprs = [c for k, c in parse_idm_blocks(climate_header) if k == 'expr']
    new_loc_expr = next(
        (e for e in climate_exprs if get_expr_info(e)[0] == 'LOCATION'), None
    )
    new_clim_expr = next(
        (e for e in climate_exprs if get_expr_info(e)[0] == 'CLIMATE-DEF'), None
    )
    new_loc_name = get_expr_info(new_loc_expr)[1] if new_loc_expr else None
    new_clim_name = get_expr_info(new_clim_expr)[1] if new_clim_expr else None

    # Parse generated shades
    shade_exprs = [
        c for k, c in parse_idm_blocks(f'{shades_idm}\n{shade_meshes_idm}') if k == 'expr'
    ]

    # Parse generated CE-SECTIONs keyed by :N
    section_exprs = [c for k, c in parse_idm_blocks(sections_idm) if k == 'expr']
    sections_by_name: Dict[Optional[str], str] = {}
    section_order: List[Optional[str]] = []
    for sec in section_exprs:
        _, sec_name = get_expr_info(sec)
        sections_by_name[sec_name] = sec
        section_order.append(sec_name)

    # Prepare CE-ZONEs keyed by :N
    zones_by_name: Dict[str, str] = {
        zn: f'((CE-ZONE :N "{zn}" :T ZONE))' for zn in zone_names
    }

    handled_sections = set()
    handled_zones = set()
    found_doc_header = False
    found_loc = False
    found_clim = False
    found_site = False
    replaced_loc = False
    replaced_clim = False

    # First pass: update matching blocks in-place and track insertion landmarks
    processed: List[Tuple[str, str]] = []
    for kind, content in blocks:
        if kind == 'comment':
            if content.lstrip().startswith(';[end of '):
                continue  # will write updated footer at the end
            processed.append((kind, content))
            continue

        if kind != 'expr':
            processed.append((kind, content))
            continue

        tag, name = get_expr_info(content)

        if tag == 'DOCUMENT-HEADER':
            found_doc_header = True
            content = _set_kw_value(content, ':N', f'"{bldg_name}"')
        elif tag == 'LOCATION':
            found_loc = True
            if has_location and new_loc_expr and name == new_loc_name:
                content = new_loc_expr
                replaced_loc = True
        elif tag == 'CLIMATE-DEF':
            found_clim = True
            if has_epw and new_clim_expr and name == new_clim_name:
                content = new_clim_expr
                replaced_clim = True
        elif tag == ':RES' and name == 'LOCATION':
            if has_location:
                content = _set_kw_value(content, ':V', f'"{city}"')
        elif tag == ':RES' and name == 'CLIMATE-DEF':
            if has_epw and new_clim_name:
                content = _set_kw_value(content, ':V', f'"{new_clim_name}"')
        elif tag == 'SOURCE-FILE' and name == 'CLIMATE-FILE':
            if has_epw:
                content = _update_source_file(content, prn_path, start_air)
        elif tag == 'SITE-OBJECT' and name == 'SITE':
            found_site = True
            content = _update_site_object(content, north_angle, shade_exprs)
        elif tag == 'CE-SECTION':
            if name in sections_by_name:
                content = sections_by_name[name]
                handled_sections.add(name)
        elif tag == 'CE-ZONE':
            if name in zones_by_name:
                content = zones_by_name[name]
                handled_zones.add(name)

        processed.append((kind, content))

    # Build expressions that still need to be inserted
    remaining_sections = [
        sections_by_name[sn] for sn in section_order if sn not in handled_sections
    ]
    remaining_zones = [
        zones_by_name[zn] for zn in zone_names if zn not in handled_zones
    ]

    # Insert new LOCATION / CLIMATE-DEF if not replaced in-place
    loc_to_insert = None
    if has_location and new_loc_expr and not replaced_loc:
        loc_to_insert = new_loc_expr
    elif not found_loc and new_loc_expr:
        loc_to_insert = new_loc_expr

    clim_to_insert = None
    if has_epw and new_clim_expr and not replaced_clim:
        clim_to_insert = new_clim_expr
    elif not found_clim and new_clim_expr:
        clim_to_insert = new_clim_expr

    # Helper to find last index of an expression with a given tag
    def _last_expr_idx(target_tag: str) -> Optional[int]:
        last = None
        for idx, (k, c) in enumerate(processed):
            if k == 'expr' and get_expr_info(c)[0] == target_tag:
                last = idx
        return last

    def _first_expr_idx(target_tag: str) -> Optional[int]:
        for idx, (k, c) in enumerate(processed):
            if k == 'expr' and get_expr_info(c)[0] == target_tag:
                return idx
        return None

    def _insert_exprs_after(anchor_idx: Optional[int], exprs: List[str]):
        if not exprs:
            return
        insert_items: List[Tuple[str, str]] = []
        for e in exprs:
            insert_items.append(('ws', '\n'))
            insert_items.append(('expr', e.strip()))
        if anchor_idx is None:
            # Strip trailing whitespace before appending
            while processed and processed[-1][0] == 'ws':
                processed.pop()
            processed.extend(insert_items)
        else:
            pos = anchor_idx + 1
            if pos < len(processed) and processed[pos][0] != 'ws':
                insert_items.append(('ws', '\n'))
            processed[pos:pos] = insert_items

    def _insert_before_connections(exprs: List[str]):
        conn_idx = _first_expr_idx('CONNECTIONS')
        if conn_idx is not None:
            anchor = conn_idx - 1 if conn_idx > 0 else None
            if anchor is None:
                insert_items: List[Tuple[str, str]] = []
                for e in exprs:
                    insert_items.append(('expr', e.strip()))
                    insert_items.append(('ws', '\n'))
                processed[0:0] = insert_items
            else:
                _insert_exprs_after(anchor, exprs)
        else:
            _insert_exprs_after(None, exprs)

    if not found_doc_header:
        doc_hdr = (
            f'(DOCUMENT-HEADER :TYPE BUILDING :N "{bldg_name}" :MS 6 :CK '
            '((RECENT (WINDEF . "Double Clear Air (WIN7)"))) '
            f':PARENT ICE :APP (ICE :VER {version}))'
        )
        processed[0:0] = [('comment', f';IDA {version} Data UTF-8\n'), ('expr', doc_hdr), ('ws', '\n')]
    elif not processed or processed[0][0] != 'comment' or not processed[0][1].startswith(';IDA'):
        processed.insert(0, ('comment', f';IDA {version} Data UTF-8\n'))

    if loc_to_insert:
        anchor = _last_expr_idx('LOCATION')
        if anchor is None:
            anchor = _last_expr_idx('DOCUMENT-HEADER')
        _insert_exprs_after(anchor, [loc_to_insert])

    if clim_to_insert:
        anchor = _last_expr_idx('CLIMATE-DEF')
        if anchor is None:
            anchor = _last_expr_idx('LOCATION')
        if anchor is None:
            anchor = _last_expr_idx('DOCUMENT-HEADER')
        _insert_exprs_after(anchor, [clim_to_insert])

    if not found_site:
        na = 0 if north_angle is None else north_angle
        if shade_exprs:
            shades_body = '\n'.join(f'  {s.strip()}' for s in shade_exprs)
            site_str = (
                '((SITE-OBJECT :N SITE)\n'
                ' (:PAR :N SITE-AREA :V #(-100.0 -80.0 150.0 100.0))\n'
                f' (:PAR :N ORIENTATION :V {na})\n'
                f' ((AGGREGATE :N ARCDATA)\n{shades_body}))'
            )
        else:
            site_str = (
                '((SITE-OBJECT :N SITE)\n'
                ' (:PAR :N SITE-AREA :V #(-100.0 -80.0 150.0 100.0))\n'
                f' (:PAR :N ORIENTATION :V {na}))'
            )
        _insert_before_connections([site_str])

    if remaining_sections:
        anchor = _last_expr_idx('CE-SECTION')
        if anchor is not None:
            _insert_exprs_after(anchor, remaining_sections)
        else:
            _insert_before_connections(remaining_sections)

    if remaining_zones:
        anchor = _last_expr_idx('CE-ZONE')
        if anchor is None:
            anchor = _last_expr_idx('CE-SECTION')
        if anchor is not None:
            _insert_exprs_after(anchor, remaining_zones)
        else:
            _insert_before_connections(remaining_zones)

    # Ensure trailing newline and footer
    while processed and processed[-1][0] == 'ws':
        processed.pop()
    result = ''.join(c for _, c in processed)
    if not result.endswith('\n'):
        result += '\n'
    result += f'\n;[end of {bldg_name}.idm]\n'
    return result
