"""Packed private query state for the registered chord and quadratic bounds."""
from collections import Counter
import ctypes
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from upstream import AMPLITUDE, DIM, HERE, LEAF, PREC, T, UNIT, base_factor, ceil_div

F = 2*16*AMPLITUDE
SLOPE_BITS = 64
PRICES = (1, 3, 5, 7)
ROW_BYTES = 17
Q_BYTES = 24


class Unsupported(ArithmeticError):
    """Fail closed on an unrepresentable fixed-width input or interval."""


def positive_root_up(numerator, denominator):
    """Least integer r at least sqrt(numerator/denominator)."""
    if numerator < 0 or denominator <= 0:
        raise ValueError('square-root domain')
    return 0 if numerator == 0 else 1 + isqrt((numerator-1)//denominator)


def chord_code(gain, width):
    return ceil_div(gain << SLOPE_BITS, width) if width else 0


def quadratic_linear(base, gain, width, exponent):
    if not width or not gain:
        return 0
    numerator = (base * width) << max(0, exponent)
    denominator = 128 << (2*max(0, -exponent))
    return min(gain, positive_root_up(numerator*numerator, denominator))


def intercept(linear, gain, width, rate_num, rate_den):
    """Ceiling of max_{y in [0,1]} linear*y+(gain-linear-rate*width²)*y²."""
    penalty = rate_num*width*width
    bend = penalty - rate_den*(gain-linear)
    if 2*bend <= rate_den*linear:
        return ceil_div(rate_den*gain-penalty, rate_den)
    return ceil_div(rate_den*linear*linear, 4*bend)


class Traffic:
    def __init__(self):
        self.reads, self.writes = Counter(), Counter()

    def read(self, name, count):
        self.reads[name] += count

    def write(self, name, count):
        self.writes[name] += count

    def report(self):
        return {'reads_B':dict(self.reads), 'writes_B':dict(self.writes),
                'logical_total_B':sum(self.reads.values())+sum(self.writes.values())}


class UpperExp:
    """Upper factors only, no per-point memoization. Every table access is priced."""
    stride = 21
    capacity = 8*256*stride

    def __init__(self, exponent, traffic):
        self.traffic = traffic
        self.table = bytearray(self.capacity)
        traffic.write('expanded_exp_table_zero_fill', self.capacity)
        base = base_factor(exponent)[1]
        for byte in range(8):
            value = UNIT
            for digit in range(256):
                start = self.stride*(256*byte+digit)
                self.table[start:start+self.stride] = value.to_bytes(self.stride, 'little')
                value = ceil_div(value*base, UNIT)
            base = value
        traffic.write('expanded_exp_table', self.capacity)

    def upper(self, gap):
        if gap < 0 or gap >= 1 << 64:
            raise Unsupported('expanded positive gap outside the 64-bit factor table')
        value, byte = UNIT, 0
        steps = 0
        while gap:
            gap, digit = divmod(gap, 256)
            if digit:
                offset = self.stride*(byte*256+digit)
                factor = int.from_bytes(self.table[offset:offset+self.stride], 'little')
                value = ceil_div(value*factor, UNIT)
                steps += 1
            byte += 1
        self.traffic.read('expanded_exp_table', steps*self.stride)
        return min(T, 1 + (value >> (PREC-53)))


class Kernel:
    def __init__(self):
        self.directory = tempfile.TemporaryDirectory(prefix='kv-compact-projection-')
        library = Path(self.directory.name)/'projection.so'
        subprocess.run(['cc','-std=c99','-O2','-Wall','-Wextra','-Werror','-fPIC','-shared',
                        str(HERE/'projection.c'),'-o',str(library)], check=True)
        self.lib = ctypes.CDLL(str(library))
        self.fn = self.lib.code_dots
        self.fn.argtypes = [ctypes.c_char_p,ctypes.c_char_p,ctypes.c_void_p,ctypes.c_void_p]
        self.fn.restype = None

    def apply(self, block, v, out, traffic):
        if v.shape != (128,2) or v.dtype != np.dtype('int64') or len(block.high)!=4096 or len(block.low)!=4096:
            raise Unsupported('unsupported projection input layout')
        packed = np.ascontiguousarray(v)
        if packed is not v:
            traffic.read('weighted_span_contiguous_copy',v.nbytes)
            traffic.write('weighted_span_contiguous_copy',v.nbytes)
        if 15*max(sum(abs(int(t)) for t in packed[:,h]) for h in (0,1)) >= 1 << 63:
            raise Unsupported('compressed coordinate dot would overflow int64')
        traffic.read('weighted_span_width_check',v.nbytes)
        self.fn(block.high,block.low,packed.ctypes.data,out.ctypes.data)
        traffic.read('previously_decoded_high_low_planes',8192)
        traffic.read('weighted_spans_per_eight_row_projection_tile',16*v.nbytes)
        traffic.write('block_code_dot_tile',out.nbytes)


def byte_width(bound):
    return max(1,(bound.bit_length()+7)//8)


class StateLayout:
    def __init__(self, max_factors, dual):
        self.dual = dual
        self.widths = [Q_BYTES] * (2 if dual else 1)
        self.groups = []
        for b in max_factors:
            at = len(self.widths)
            mass = byte_width(LEAF*b*T)
            self.widths += [mass,mass,byte_width(LEAF*b),byte_width(LEAF*(b*T << SLOPE_BITS)**2)]
            if dual:
                self.widths += [mass]*(1+len(PRICES))
            self.groups.append(at)
        self.size = sum(self.widths)

    def blank(self):
        return [0]*len(self.widths)

    def new_bounds(self, rec):
        budget = rec[0]
        if budget < 0:
            raise Unsupported('negative residual energy')
        result = []
        for at in self.groups:
            cap,base,slack,slopes = rec[at:at+4]
            if not budget or cap == base:
                result.append(base)
                continue
            best = min(cap,base+slack+positive_root_up(budget*slopes,1 << (2*SLOPE_BITS)))
            if self.dual:
                total = rec[at+4]
                for k,j in enumerate(PRICES):
                    best = min(best,base+slack+ceil_div(total*budget, rec[1] << j)+rec[at+5+k])
            result.append(best)
        return result


class StateStore:
    def __init__(self, records, layout, traffic):
        self.layout, self.traffic = layout, traffic
        self.data = bytearray(records*layout.size)
        traffic.write('block_state_zero_fill', len(self.data))

    def put(self, block_head, fields):
        offset = block_head*self.layout.size
        for x,width in zip(fields,self.layout.widths):
            if x < 0 or x.bit_length()>8*width:
                raise Unsupported('block-state integer outside its packed field')
            self.data[offset:offset+width] = x.to_bytes(width,'little')
            offset += width
        self.traffic.write('packed_block_state',self.layout.size)

    def get(self, block_head):
        offset = block_head*self.layout.size
        out=[]
        for width in self.layout.widths:
            out.append(int.from_bytes(self.data[offset:offset+width],'little'))
            offset+=width
        self.traffic.read('packed_block_state',self.layout.size)
        return out


class Compact:
    def __init__(self, arm, reader, maximum, qexp, summary, cap, seen, dots, norms, kernel):
        self.arm,self.reader,self.maximum,self.cap,self.norms = arm,reader,maximum,cap,norms
        self.dual = arm == 'quadratic'
        self.exp = reader.grid+qexp-13
        self.traffic = tr = Traffic()
        self.rows = bytearray(2*reader.pool*ROW_BYTES)
        tr.write('row_state_zero_fill',len(self.rows))
        max_factors = [1]
        if norms is not None:
            max_factors.append(max(map(int,norms),default=0))
            tr.read('norm_width_scan',norms.nbytes)
        self.layout = StateLayout(max_factors,self.dual)
        self.states = StateStore(2*len(reader.blocks),self.layout,tr)
        self.totals = [[0]*len(max_factors) for h in (0,1)]
        self.removals = [0,0]
        self.total_width = sum(byte_width(max(1,reader.pool)*T*b) for b in max_factors)
        tr.write('running_totals',2*self.total_width)
        self.exp_table_B = UpperExp.capacity
        table = UpperExp(self.exp,tr)
        cells,means,radii = summary.decode()
        if cells != 16 or not np.all(reader.paid):
            raise Unsupported('all sixteen-cell planes must be funded')
        tr.read('paid_plane_check',reader.paid.nbytes)
        tr.read('spectral_wire_descriptor',128)
        parts = np.empty((LEAF,2),dtype='i8')
        for g,block in enumerate(reader.blocks):
            bottom,v,_ = reader.end[g]
            kernel.apply(block,v,parts,tr)
            # One sweep computes both centres and energies; the fused C decoder uses independent prepaid fields.
            p0=[F*int(x) for x in bottom]
            energy=[0,0]
            for j in range(DIM):
                m=int(means[g,j])
                for h in (0,1):
                    weighted=int(v[j,h]);p0[h]+=(AMPLITUDE+m)*weighted;energy[h]+=weighted*weighted
            tr.read('spectral_wire_mean_radius',2*DIM+2)
            tr.read('block_centre_energy_common_inputs',v.nbytes+bottom.nbytes)
            radius=int(radii[g])
            for h in (0,1):
                rec=self.layout.blank()
                rec[0]=radius**2*energy[h]
                for k in range(LEAF):
                    i=g*LEAF+k
                    p=p0[h]+2*AMPLITUDE*int(parts[k,h])
                    if seen[i]:
                        rec[0]-=(F*int(dots[i,h])-p)**2
                        tr.read('initial_paid_native_dots',8)
                        continue
                    ceiling=int(cap[i,h]);cut=F*min(int(reader.upper[i,h]),int(maximum[h]))
                    width=max(0,cut-p)
                    base=min(ceiling,table.upper(F*int(maximum[h])-p)) if width else ceiling
                    self.put_row(i,h,p,base)
                    factors=self.factors(i)
                    slope=chord_code(ceiling-base,width)
                    for at,b in zip(self.layout.groups,factors):
                        rec[at]+=b*ceiling;rec[at+1]+=b*base;rec[at+2]+=b;rec[at+3]+=(b*slope)**2
                    tr.read('initial_shared_support_cap',16)
                if rec[0]<0:
                    raise Unsupported('writer energy below already paid squared residuals')
                if self.dual:
                    rec[1]=rec[0]
                    for at in self.layout.groups:
                        rec[at+4]=rec[at]-rec[at+1]
                    if rec[1]:
                        for k in range(LEAF):
                            i=g*LEAF+k
                            if seen[i]:
                                continue
                            p,base=self.get_row(i,h)
                            gain,width=self.gain_width(i,h,p,base)
                            self.change_intercepts(rec,self.factors(i),gain,width,base,1)
                        tr.read('dual_second_pass_seen',LEAF)
                self.states.put(2*g+h,rec)
                self.totals[h]=[s+b for s,b in zip(self.totals[h],self.layout.new_bounds(rec))]
                tr.read('running_totals',self.total_width)
                tr.write('running_totals',self.total_width)
                tr.read('initial_seen_bitmap',LEAF)
            tr.read('block_code_dot_tile',parts.nbytes)
        # The expanded-grid table, projection tile and contiguous conversion have scope only during setup.

    def factors(self,i):
        if self.norms is None:
            return (1,)
        self.traffic.read('common_norm_factor',self.norms.dtype.itemsize)
        return (1,int(self.norms[i]))

    def put_row(self,i,h,p,b):
        if not -(1 << 79) <= p < 1 << 79 or not 0 <= b <= T:
            raise Unsupported('row outside the packed proxy or ticket range')
        loc=(2*i+h)*ROW_BYTES
        self.rows[loc:loc+10]=p.to_bytes(10,'little',signed=True)
        self.rows[loc+10:loc+17]=b.to_bytes(7,'little')
        self.traffic.write('packed_row_proxy_baseline',ROW_BYTES)

    def get_row(self,i,h):
        loc=(2*i+h)*ROW_BYTES
        self.traffic.read('packed_row_proxy_baseline',ROW_BYTES)
        return (int.from_bytes(self.rows[loc:loc+10],'little',signed=True),
                int.from_bytes(self.rows[loc+10:loc+17],'little'))

    def gain_width(self,i,h,p,base):
        self.traffic.read('shared_support_cap_reread',16)
        return int(self.cap[i,h])-base,max(0,F*min(int(self.reader.upper[i,h]),int(self.maximum[h]))-p)

    def change_intercepts(self,rec,factors,gain,width,base,sign):
        A=quadratic_linear(base,gain,width,self.exp)
        if not gain:
            return
        for at,b in zip(self.layout.groups,factors):
            if not b or not rec[at+4]:
                continue
            for k,j in enumerate(PRICES):
                rec[at+5+k] += sign*intercept(b*A,b*gain,width,rec[at+4],rec[1] << j)

    def bounds(self,h):
        self.traffic.read('running_totals',self.total_width)
        return self.totals[h]

    def remove(self,i,h,dot):
        self.traffic.read('new_paid_dot_for_residual',8)
        g=i//LEAF
        p,base=self.get_row(i,h)
        gain,width=self.gain_width(i,h,p,base)
        rec=self.states.get(2*g+h)
        old=self.layout.new_bounds(rec)
        rec[0]-=(F*int(dot)-p)**2
        if rec[0]<0:
            raise Unsupported('paid original dot exceeds remaining squared budget')
        factors=self.factors(i)
        slope=chord_code(gain,width)
        for at,b in zip(self.layout.groups,factors):
            rec[at]-=b*(gain+base);rec[at+1]-=b*base;rec[at+2]-=b;rec[at+3]-=(b*slope)**2
        if self.dual and rec[1]:
            self.change_intercepts(rec,factors,gain,width,base,-1)
        new=self.layout.new_bounds(rec)
        self.states.put(2*g+h,rec)
        self.totals[h]=[s+a-b for s,a,b in zip(self.totals[h],new,old)]
        self.traffic.read('running_totals',self.total_width)
        self.traffic.write('running_totals',self.total_width)
        self.removals[h]+=1

    def bill(self):
        # At most one native contiguous span copy and one 128x2 output tile coexist.
        live=len(self.rows)+len(self.states.data)+2*self.total_width
        return {'packed_rows_B':len(self.rows),'bytes_per_pool_row_per_head':ROW_BYTES,
                'packed_blocks_B':len(self.states.data),'bytes_per_block_per_head':self.layout.size,
                'field_widths_B':self.layout.widths,'persistent_private_payload_B':live,
                'expanded_factor_table_B':self.exp_table_B,'coordinate_tile_B':LEAF*2*8,
                'contiguous_span_copy_upper_B':DIM*2*8,'fused_tile_scalars_B':(8*2+4*2)*8,
                'private_buffer_peak_including_fused_tile_upper_B':live+self.exp_table_B+(DIM+LEAF)*2*8+(8*2+4*2)*8,
                'two_head_mass_total_register_width_B':2*self.total_width,
                'head_removals':self.removals,'private_accesses':self.traffic.report()}
