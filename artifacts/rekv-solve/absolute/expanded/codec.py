"""Check executable bit fields and disk sizes of the split BF16 reader."""
import numpy as np

def mask(widths):
    return (np.arange(16)[None,:] < widths[:,None]).reshape(-1)

def pack(row,width):
    bits=np.unpackbits(row.astype('<u2').view('u1'),bitorder='little',axis=1)
    return np.packbits(bits[:,mask(width)],bitorder='little').tobytes()

def unpack(blob,width,c):
    total=int(c*width.sum())
    data=np.unpackbits(np.frombuffer(blob,'u1',count=(total+7)//8),bitorder='little',count=total)
    bits=np.zeros((c,16*128),dtype='u1')
    bits[:,mask(width)]=data.reshape(c,-1)
    return np.packbits(bits,axis=1,bitorder='little').view('<u2')
