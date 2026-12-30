"""Build-only hooks for the EPFL 1.2 MTASKS_AP snapshot (Apache-2.0).

Run on a disposable *copy* of native/srcs before invoking make. No new
objects, ABI wrappers, Fortran record markers, or modifications to the
equilibrium/element integrals are needed. See terpsichore.matrix.
"""
from hashlib import sha256
from pathlib import Path
import argparse


ORIGINAL = "c489eaa71d330f14646ec505b601323e2d5edd51eea8349ead2f6f35bcff3652"

DECLARATIONS = """C     LYH2: optional unformatted stream interchange (one eigensystem)
      character(8) lyh_export,lyh_import,lyh_capture
      integer lyh_u,lyh_k
"""

EXPORT = """C     LYH2: after FILTER (Jacobian sign), before PAMERA shift.
      call get_environment_variable('TERPS_EXPORT',lyh_export)
      call get_environment_variable('TERPS_IMPORT',lyh_import)
      call get_environment_variable('TERPS_CAPTURE',lyh_capture)
      if (storage_size(1.).ne.64.or.storage_size(1).ne.32)
     &    error stop 'LYH2 requires REAL*8, INTEGER*4'
      if (nev.ne.1.or.igreen.ne.0.or.nitmax.lt.2)
     &    error stop 'LYH2 requires NEV=1, IGREEN=0, NITMAX>=2'
      if (lyh_import.eq.'1'.and.lyh_export.eq.'1')
     &    error stop 'LYH2 import and export conflict'
      if (lyh_export.eq.'1') then
C     The lower off-diagonal arrays already hold the transposes
C     needed for Python C-order. Check these equalities before
C     discarding the redundant blocks. BL/BU only have initialized
C     upper triangles; never read or export the other triangle.
         do i=1,nd+1
            if (any(b(:,:,i-1).ne.transpose(b(:,:,i-1))).or.
     &          any(bb(:,:,i-1).ne.transpose(bb(:,:,i-1))))
     &         error stop 'LYH2 nonsymmetric B or BB'
         enddo
         do i=1,nd
            if (any(d(:,:,i).ne.transpose(d(:,:,i))).or.
     &          any(a(:,:,i).ne.transpose(c(:,:,i))).or.
     &          any(f(:,:,i).ne.transpose(e(:,:,i))).or.
     &          any(h(:,:,i).ne.transpose(g(:,:,i))))
     &         error stop 'LYH2 nonsymmetric W'
            if (any(bd(:,:,i).ne.transpose(bd(:,:,i))).or.
     &          any(ba(:,:,i).ne.transpose(bc(:,:,i))).or.
     &          any(bf(:,:,i).ne.transpose(be(:,:,i))).or.
     &          any(bh(:,:,i).ne.transpose(bg(:,:,i))))
     &         error stop 'LYH2 nonsymmetric K'
         enddo
         open(newunit=lyh_u,file='pencil.bin',status='replace',
     &        action='write',form='unformatted',access='stream',
     &        convert='little_endian')
         write(lyh_u) 'TERPSWK2',ni,nd,md,modelk
         write(lyh_u) al0,walf,ms,ns,ql,s,aiota,pth
         write(lyh_u) b,f,a,d,h
         write(lyh_u) bb,bf,ba,bd,bh
         do i=1,nd
            write(lyh_u) ((bu(j,lyh_k,i),j=1,lyh_k),lyh_k=1,md)
            write(lyh_u) ((bl(j,lyh_k,i),j=1,lyh_k),lyh_k=1,md)
         enddo
         close(lyh_u)
         if (lyh_capture.ne.'1') stop
      endif
"""

IMPORT = """C     LYH2: optional replay of a real Python vector through ENERGY.
        if (lyh_import.eq.'1') then
           open(newunit=lyh_u,file='vector.bin',status='old',
     &          action='read',form='unformatted',access='stream',
     &          convert='little_endian')
           read(lyh_u) lyh_k
           if (lyh_k.ne.na) error stop 'LYH2 bad vector length'
           read(lyh_u) (xi(:,i-1),eta(:,i),i=1,nd),xi(:,nd)
           close(lyh_u)
        else
"""

CAPTURE = """        endif
        if (lyh_capture.eq.'1') then
           open(newunit=lyh_u,file='reference.bin',status='replace',
     &          action='write',form='unformatted',access='stream',
     &          convert='little_endian')
           write(lyh_u) (xi(:,i-1),eta(:,i),i=1,nd),xi(:,nd)
           close(lyh_u)
        endif
C     LYH2: PARVEC omits RMU for MODELK=1 and outside the plasma.
C     Pad these slots deterministically; zero means unavailable.
        rmu = 0.
"""


def instrument(srcs: Path) -> None:
    path = (Path(srcs) / "mtasks_ap.f").resolve(strict=True)
    pristine = Path(__file__).resolve().parents[1] / "native/srcs/mtasks_ap.f"
    if pristine.exists() and path.samefile(pristine):
        raise ValueError("instrument only a build copy, not native/srcs")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != ORIGINAL:
        raise ValueError("unexpected mtasks_ap.f; verify source anchors before rebuilding")
    text = raw.decode("ascii")
    for marker, hook in (
        ("      integer IEF,NCASE", DECLARATIONS),
        ("C     SAVE ALL MATRICES -> UNIT 27", EXPORT),
        ("        call PAMERA(", IMPORT),
        ("C     ENERGY: RECONSTRUCTS", CAPTURE),
    ):
        if text.count(marker) != 1:
            raise ValueError("invalid insertion marker " + marker)
        text = text.replace(marker, hook + marker)
    path.write_bytes(text.encode("ascii"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("srcs", type=Path)
    instrument(parser.parse_args().srcs)
