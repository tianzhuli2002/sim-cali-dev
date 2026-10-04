"""Geometry of opt-in W observations; no rates, transfers or tagging factors."""
from dataclasses import dataclass
import math

@dataclass(frozen=True)
class WObservation:
    family: str
    parents: tuple[str, ...]
    edges: tuple[float, ...] = ()

    def __post_init__(self):
        if self.family not in {'mjj', 'mult3', 'sv_state', 'sv_pair', 'pcbt100_sv'}:
            raise ValueError(f'Unsupported W observation {self.family}')
        if not self.parents or len(set(self.parents)) != len(self.parents):
            raise ValueError('W observation requires distinct ordered PCBT parents')
        for pair in self.parents:
            parts=pair.split('x')
            if len(parts)!=2 or any(p not in {'100','90','85','77','70','65'} for p in parts):
                raise ValueError(f'Invalid ordered W PCBT parent {pair}')
            if self.family=='pcbt100_sv' and parts.count('100')!=1:
                raise ValueError(f'PCBT100-side SV requires exactly one untagged probe: {pair}')
        if self.family in {'mjj','mult3','sv_pair'}:
            if not self.edges or any(not math.isfinite(x) for x in self.edges) or any(a>=b for a,b in zip(self.edges,self.edges[1:])):
                raise ValueError(f'{self.family} requires finite increasing source edges')
            if self.edges[0]<=0 or (self.family=='mult3' and self.edges[-1]>=1):
                raise ValueError(f'Invalid {self.family} interior edges {self.edges}')
        elif self.family=='pcbt100_sv' and self.edges:
            if (any(not math.isfinite(x) or x<=0 for x in self.edges)
                    or any(a>=b for a,b in zip(self.edges,self.edges[1:]))):
                raise ValueError(f'Invalid active-probe mSV source edges {self.edges}')
        elif self.edges:
            raise ValueError(f'{self.family} does not take edges')

    @property
    def source_family(self):
        return 'Reconstruction' if self.family in {'mjj','mult3'} else 'SVPair'

    @property
    def categories(self):
        if self.family=='pcbt100_sv':return ('inclusive',)
        if self.family=='sv_state':return ('neither','W1only','W2only','both')
        states=('invalid',)+tuple(f'bin{i}' for i in range(len(self.edges)+1))
        return tuple(a+'-'+b for a in states for b in states) if self.family=='sv_pair' else states

    def category(self, first, second=None):
        def state(value):
            if value<0:return 'invalid'
            return 'bin'+str(sum(value>=edge for edge in self.edges))
        if self.family=='pcbt100_sv':return 'inclusive'
        if self.family=='sv_state':return 'both' if first>=0 and second>=0 else 'W1only' if first>=0 else 'W2only' if second>=0 else 'neither'
        return state(first)+'-'+state(second) if self.family=='sv_pair' else state(first)

    def label(self, parent, category, flavour=None):
        wp1,wp2=parent.split('x')
        label=f'Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}_Obs_{self.family}_{category}'
        return label+('_'+flavour if flavour else '')


def observations_from_rows(rows):
    out=tuple(WObservation(r['family'],tuple(r['parents']),tuple(float(x) for x in r.get('edges',()))) for r in rows)
    projected={(r.family,parent) for r in out for parent in r.parents}
    if len(projected)!=sum(len(r.parents) for r in out):
        raise ValueError('Duplicate W observation family for a PCBT parent')
    return out
