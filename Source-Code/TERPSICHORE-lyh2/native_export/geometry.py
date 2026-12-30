"""Build hook: end the equilibrium stage before stability assembly."""
from pathlib import Path
import sys

# Keep the native source distribution unchanged. Use the same angular order
# as COSPOL (theta fast), and never export undefined ghost points.
HOOK = """C     Modified for TERPSICHORE-lyh2: export mapped equilibrium.
      block
      use compam, only: al0
      character(8) stage,audit
      integer unit
      call get_environment_variable('TERPS_FIELDS',stage)
      if (stage.eq.'1') then
        open(newunit=unit,file='fields.bin',status='replace',
     &       action='write',form='unformatted',access='stream',
     &       convert='little_endian')
        write(unit) 'TERPSF02',ni,nvi,nj,nk,nper,lmns,modelk
        write(unit) al0,walf,cospar,ms,ns,ql,s,aiota,pth
        write(unit) ftp(1:ni),fpp(1:ni)
        if(ivac.gt.0) write(unit) ftp(ni+1),fpp(ni+1)
        write(unit) ci,cj,ftpp(1:ni),fppp(1:ni),cip,cjp,pp
        write(unit) bjac(:,1:ni),bjacs(:,1:ni),sigbs(:,1:ni)
        write(unit) sigmab,taub,gparp,gperp,pphotj,parjp,parkur
        write(unit) gssl(:,1:nvi),gstl(:,1:nvi),gssu(:,1:nvi)
        write(unit) gspl(:,1:ni)
        if(ivac.gt.0) then
          write(unit) gppl(:,ni+1:nvi),gtpl(:,ni+1:nvi)
          write(unit) gttl(:,ni+1:nvi)
        endif
        close(unit)
        call get_environment_variable('TERPS_EXPORT',audit)
        if(audit.ne.'1') stop
      endif
      end block
"""


VEQ = """C     Modified for lyh2: VEQREC audit checkpoint.
      block
      character(8) stage
      integer u
      call get_environment_variable('TERPS_FIELDS',stage)
      if(stage.eq.'1') then
        open(newunit=u,file='veqrec.bin',status='replace',
     &       action='write',form='unformatted',access='stream',
     &       convert='little_endian')
        write(u) s,ftp(1:ni),fpp(1:ni),civ,cjv,vvp,aiota,pth,
     &    pvp(1:ni-1),pvpi(1:ni-1),equiv(1:ni-1),fvl(1:lmnl,1:ni),
     &    r(:,1:ni),z(:,1:ni),vjac(:,1:ni),vl(:,1:ni),
     &    vbp(:,1:ni),vbt(:,1:ni),vbsq(:,1:ni)
        close(u)
      endif
      end block
"""


def patch(folder):
    path = Path(folder) / "tprgl0_block_ap.f"
    if path.resolve() == Path(__file__).resolve().parents[1] / "native/srcs/tprgl0_block_ap.f":
        raise ValueError("use the build copy")
    data = path.read_bytes()
    # PHIP1 was deallocated. Its sign has no active consumer in 1.2.
    for old, new in [
        (b"      phsign = phip1(nsin) / abs(phip1(nsin))",
         b"C     lyh2: removed dead read of deallocated PHIP1"),
        (b"      deallocate (CIVP,", VEQ.encode() + b"      deallocate (CIVP,"),
        (b"      call FOURIN(", HOOK.encode() + b"      call FOURIN("),
    ]:
        if data.count(old) != 1:
            raise ValueError(f"unexpected upstream marker: {old!r}")
        data = data.replace(old, new)
    path.write_bytes(data)


if __name__ == "__main__":
    patch(sys.argv[1])
