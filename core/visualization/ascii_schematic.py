#!/usr/bin/env python3
"""Parse qsp_schematic.tex and render an ASCII grid of node positions."""
import re, sys

# Compartment offsets (col_start, row_start)
COMPARTMENTS = {
    'PERI': (0, 0),
    'DLN': (0, 2),
    'CENT': (5, 2),
    'TUM': (10, 2),
    'ID': (0, 17),
}

GRID_COLS = 23
GRID_ROWS = 20

def parse_nodes(tex_path):
    """Extract node positions and labels from tex file."""
    nodes = []
    with open(tex_path) as f:
        text = f.read()

    # Match \node[...] (name) at \gridcenterrel{col}{row}{START}{START} {Label};
    pat = re.compile(
        r'\\node\[.*?\]\s*\((\w+)\)\s*at\s*\\gridcenterrel\{(\d+)\}\{(\d+)\}'
        r'\{\\(\w+)\}\{\\(\w+)\}\s*\{([^}]*)\}',
        re.DOTALL
    )
    for m in pat.finditer(text):
        name = m.group(1)
        rel_col = int(m.group(2))
        rel_row = int(m.group(3))
        col_start_name = m.group(4)
        row_start_name = m.group(5)
        label = m.group(6)
        # Clean up latex in label
        label = label.replace('\\', '').replace('$', '').replace('gamma', 'γ').replace('beta', 'β')

        # Map macro names to compartments
        comp_map = {
            'PERICOLSTART': 'PERI', 'PERIROWSTART': 'PERI',
            'DLNCOLSTART': 'DLN', 'DLNROWSTART': 'DLN',
            'CENTCOLSTART': 'CENT', 'CENTROWSTART': 'CENT',
            'TUMCOLSTART': 'TUM', 'TUMROWSTART': 'TUM',
            'IDCOLSTART': 'ID', 'IDROWSTART': 'ID',
        }
        comp = comp_map.get(col_start_name, '?')
        col_off, row_off = COMPARTMENTS.get(comp, (0, 0))
        abs_col = col_off + rel_col
        abs_row = row_off + rel_row
        nodes.append((abs_col, abs_row, label, name))

    return nodes

def parse_edges(tex_path):
    """Extract edges from tex file."""
    edges = []
    with open(tex_path) as f:
        text = f.read()

    # Match \draw[style] (src) -- (dst);  and variants with -|, |-, -|, coordinate
    pat = re.compile(r'\\draw\[([^\]]*)\]\s*\((\w+)\)\s*[-|]+\s*\((\w+)\)')
    for m in pat.finditer(text):
        style = m.group(1)
        src = m.group(2)
        dst = m.group(3)
        if 'act' in style:
            arrow = '→'
        elif 'inhib' in style:
            arrow = '⊣'
        elif 'bidir' in style:
            arrow = '↔'
        elif 'branch' in style:
            arrow = '○'
        else:
            arrow = '—'
        edges.append((src, dst, arrow))
    return edges

def render_ascii(nodes, edges):
    """Render nodes on an ASCII grid."""
    # Build grid - each cell is ~8 chars wide, 2 lines tall
    CELL_W = 9
    CELL_H = 2
    width = GRID_COLS * CELL_W + 1
    height = GRID_ROWS * CELL_H + 1

    grid = [[' '] * width for _ in range(height)]

    # Draw compartment boundaries
    compartment_bounds = [
        ('Peripheral', 0, 23, 0, 2),
        ('dLN', 0, 5, 2, 17),
        ('Central', 5, 10, 2, 11),
        ('Tumor', 10, 23, 2, 17),
        ('Injection', 0, 10, 17, 20),
    ]

    for name, c0, c1, r0, r1 in compartment_bounds:
        x0, x1 = c0 * CELL_W, c1 * CELL_W
        y0, y1 = r0 * CELL_H, r1 * CELL_H
        # Clamp
        x1 = min(x1, width - 1)
        y1 = min(y1, height - 1)
        # Horizontal lines
        for x in range(x0, x1 + 1):
            if x < width:
                grid[y0][x] = '─' if grid[y0][x] == ' ' else grid[y0][x]
                grid[y1][x] = '─' if grid[y1][x] == ' ' else grid[y1][x]
        # Vertical lines
        for y in range(y0, y1 + 1):
            if y < height:
                grid[y][x0] = '│' if grid[y][x0] == ' ' else grid[y][x0]
                grid[y][x1] = '│' if grid[y][x1] == ' ' else grid[y][x1]
        # Corners
        grid[y0][x0] = '┌'
        grid[y0][x1] = '┐'
        grid[y1][x0] = '└'
        grid[y1][x1] = '┘'
        # Label
        lbl = f' {name} '
        lx = x0 + 1
        for i, ch in enumerate(lbl):
            if lx + i < width:
                grid[y0][lx + i] = ch

    # Place nodes
    node_pos = {}
    for col, row, label, name in nodes:
        node_pos[name] = (col, row)
        cx = col * CELL_W + CELL_W // 2
        cy = row * CELL_H + 1

        # Truncate label to fit
        lbl = label[:7]
        start_x = cx - len(lbl) // 2
        for i, ch in enumerate(lbl):
            x = start_x + i
            if 0 <= x < width and 0 <= cy < height:
                grid[cy][x] = ch

    # Print
    for row in grid:
        print(''.join(row))

    # Print edge list
    print("\n=== EDGES ===")
    for src, dst, arrow in edges:
        src_lbl = next((l for c, r, l, n in nodes if n == src), src)
        dst_lbl = next((l for c, r, l, n in nodes if n == dst), dst)
        src_pos = node_pos.get(src, '?')
        dst_pos = node_pos.get(dst, '?')
        print(f"  {src_lbl:>8} {arrow} {dst_lbl:<8}  ({src_pos} → {dst_pos})")

if __name__ == '__main__':
    tex = sys.argv[1] if len(sys.argv) > 1 else 'qsp_schematic.tex'
    nodes = parse_nodes(tex)
    edges = parse_edges(tex)
    render_ascii(nodes, edges)