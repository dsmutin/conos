"""Read only HDF5 metadata using bounded HTTP ranges; never download an atlas."""
import argparse
import io
import json
import subprocess
import h5py


class RangeFile(io.RawIOBase):
    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0
        self.blocks = {}
        self.downloaded = 0

    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset if whence == 0 else (self.pos if whence == 1 else self.size)+offset
        return self.pos

    def read(self, length=-1):
        if length < 0: length = self.size-self.pos
        end = min(self.pos+length, self.size)
        result = []
        while self.pos < end:
            block = self.pos//65536
            start = block*65536
            if block not in self.blocks:
                if self.downloaded >= 8*1024*1024:
                    raise OSError('Metadata download budget exceeded')
                stop = min(start+65535, self.size-1)
                # curl handles this host's proxy more reliably than requests.
                r = subprocess.run(['curl','-sS','-L','--retry','1','--connect-timeout','8',
                    '--max-time','20','--max-filesize','65536','--range',f'{start}-{stop}',
                    '--write-out','\n%{http_code}',self.url],capture_output=True,check=True)
                data,code=r.stdout.rsplit(b'\n',1)
                if code!=b'206': raise OSError('Server did not honor the requested byte range')
                if len(data) != stop-start+1: raise OSError('Incomplete range')
                self.blocks[block]=data; self.downloaded+=len(data)
            data = self.blocks[block]
            take = min(end-self.pos, len(data)-(self.pos-start))
            if take<=0: raise OSError('Unexpected EOF')
            result.append(data[self.pos-start:self.pos-start+take]);self.pos+=take
        return b''.join(result)

    def readinto(self, buf):
        data=self.read(len(buf));buf[:len(data)]=data;return len(data)


def main():
    p=argparse.ArgumentParser();p.add_argument('url');p.add_argument('size',type=int)
    p.add_argument('--out',required=True);p.add_argument('--first-block');args=p.parse_args()
    remote=RangeFile(args.url,args.size)
    if args.first_block:
        with open(args.first_block,'rb') as stream: remote.blocks[0]=stream.read()
    with h5py.File(remote,'r') as f:
        result=dict(url=args.url,size_bytes=args.size,root_keys=list(f.keys()))
        for key in ['layers','obs','obsm','var','uns']:
            if key in f: result[key]=list(f[key].keys())
    result['metadata_bytes_downloaded']=remote.downloaded
    with open(args.out,'w') as stream:json.dump(result,stream,indent=2)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
