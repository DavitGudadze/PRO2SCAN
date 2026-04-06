"""Data models for PRO2SCAN — Residue and Pocket."""


class Residue(dict):
    """Dict subclass for residue data. Supports both r['chain'] and r.chain access."""

    def __init__(self, chain, resnum=None, resname=None, coord=None, has_cb: bool = True, b_factor: float = 20.0, **_extra):
        d = chain if isinstance(chain, dict) else {'chain': chain, 'resnum': resnum, 'resname': resname, 'coord': coord, 'has_cb': has_cb, 'b_factor': b_factor}
        d.update(_extra)
        super().__init__(d)
        self._score = None

    def __getattr__(self, name):
        if name.startswith('_'): raise AttributeError(name)
        try: return self[name]
        except KeyError: raise AttributeError(f"Residue has no key '{name}'")

    @property
    def score(self): return self._score

    @score.setter
    def score(self, val): self._score = val


class Pocket(dict):
    """Dict subclass for pocket data. Supports both p['volume'] and p.volume access."""

    def __init__(self, peak_res_idx: int, chain: str, **kw):
        defaults = {'peak_res_idx': peak_res_idx, 'chain': chain, 'depth': 0.0, 'depth_label': 'surface', 'volume': 0.0, 'peak_residues': [], 'void_coords': [], 'peak_score': 0.0, 'water_count': 0, 'pocket_quality_score': None}
        defaults.update(kw)
        super().__init__(defaults)

    def __getattr__(self, name):
        if name.startswith('_'): raise AttributeError(name)
        try: return self[name]
        except KeyError: raise AttributeError(f"Pocket has no key '{name}'")
