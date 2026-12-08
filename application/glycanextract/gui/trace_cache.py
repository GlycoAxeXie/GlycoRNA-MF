"""Lazy, indexed XIC archives: append segments without rewriting old signals."""
from collections import OrderedDict
import numpy as np


class TraceCache:
    def __init__(self, source=None, memory_limit=256*1024*1024):
        self.sources=[];self.index={};self.memo=OrderedDict();self.bytes=0;self.overviews={};self.overview_smoothing={}
        self.memory_limit=memory_limit
        if source is not None:self.append(source)

    @property
    def files(self):return list(self.index)

    def __contains__(self,key):return key in self.index

    def __getitem__(self,key):
        if key in self.memo:
            self.memo.move_to_end(key);return self.memo[key]
        source=self.index[key]
        # Older NumPy NPZ readers linearly search all filenames on each access.
        # Read the already indexed .npy member directly, with the same parser.
        if hasattr(source,'zip'):
            member=key+'.npy' if key+'.npy' in source.zip.NameToInfo else key
            with source.zip.open(member) as stream:
                value=np.lib.format.read_array(stream,allow_pickle=False)
        else:value=source[key]
        if value.nbytes<=self.memory_limit:
            while self.memo and self.bytes+value.nbytes>self.memory_limit:
                _,old=self.memo.popitem(last=False);self.bytes-=old.nbytes
            self.memo[key]=value;self.bytes+=value.nbytes
        return value

    def append(self,source):
        if isinstance(source,(str,bytes)) or hasattr(source,'__fspath__'):source=np.load(source)
        self.sources.append(source)
        keys=set(source.files)
        if {'overview_indices','overview_offsets','overview_rt','overview_intensity'}<=keys:
            ids=self._read(source,'overview_indices');offsets=self._read(source,'overview_offsets')
            x=self._read(source,'overview_rt');y=self._read(source,'overview_intensity')
            self.overviews[id(source)]=(dict(zip(map(int,ids),range(len(ids)))),offsets,x,y)
            if {'overview_glycan_smoothing_version','overview_glycan_smoothing_points'}<=keys:
                if int(self._read(source,'overview_glycan_smoothing_version')[0])==1:
                    self.overview_smoothing[id(source)]=int(self._read(source,'overview_glycan_smoothing_points')[0])
        for key in source.files:
            if key in self.memo:self.bytes-=self.memo.pop(key).nbytes
            self.index[key]=source

    @staticmethod
    def _read(source,key):
        with source.zip.open(key+'.npy') as stream:
            return np.lib.format.read_array(stream,allow_pickle=False)

    def overview(self,index):
        source=self.index.get(f'raw_{int(index)}')
        record=self.overviews.get(id(source))
        if record is None:return None
        indices,offsets,x,y=record
        pos=indices.get(int(index))
        if pos is None:return None
        a=int(offsets[pos]);b=int(offsets[pos+1]);return x[a:b],y[a:b]

    def close(self):
        for source in self.sources:source.close()
        self.sources.clear();self.index.clear();self.memo.clear();self.overviews.clear();self.overview_smoothing.clear();self.bytes=0

    def overview_smoothing_points(self,index):
        source=self.index.get(f'raw_{int(index)}')
        return self.overview_smoothing.get(id(source))
