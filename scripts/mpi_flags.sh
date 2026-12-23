#!/bin/sh
# scripts/mpi_flags.sh <compile|link> <mpicc>
#
# Print the flags an MPI C compiler wrapper would add to a compile or a link,
# for the Makefile's MPI flavour (bwa-mem3.mpi). The build keeps its own
# compiler and only asks the wrapper for flags, so the MPI objects are compiled
# with the same CXX and flags as the rest of the tree.
#
# Tries, in order:
#   1. Open MPI:  <mpicc> --showme:compile / --showme:link
#   2. MPICH and the MPIs derived from it (Intel MPI, Cray MPICH):
#      <mpicc> -compile_info / -link_info, which print the whole command line;
#      the compiler command (every word before the first that starts with
#      '-', so a wrapped one such as MPICH_CC='ccache gcc' goes too) is
#      dropped, and of the rest a compile keeps -I, -D and -pthread and a link
#      everything else
#   3. pkg-config, for ompi-c or mpich, when the wrapper exists but answers
#      neither (so a host without <mpicc> never builds the MPI flavour by
#      itself; MPI_CPPFLAGS and MPI_LIBS can name the flags instead)
# A link gets -Wl,-rpath,<dir> for each -L<dir> outside the system library
# directories when the flags hold no rpath of their own, so a binary linked
# against an MPI outside the loader's default path (a conda or pixi
# environment) runs without LD_LIBRARY_PATH. A system directory (/lib, /lib64,
# /usr/lib, /usr/lib64 and the multiarch <dir>/<triplet>-linux-gnu) gets none:
# an rpath there would also take precedence over LD_LIBRARY_PATH for every
# other library on linkers that write the older DT_RPATH. A directory below
# them, such as RHEL's /usr/lib64/openmpi/lib, is not on the loader's default
# path and gets one.
#
# Prints nothing and exits 1 when no MPI is found.

set -u
mode=${1:-}
cc=${2:-mpicc}
case $mode in
    compile | link) ;;
    *)
        echo "usage: $0 <compile|link> <mpicc>" >&2
        exit 2
        ;;
esac

flags=
found=0
if command -v "$cc" > /dev/null 2>&1; then
    if out=$("$cc" --showme:"$mode" 2> /dev/null) && [ -n "$out" ]; then
        flags=$out
        found=1
    elif out=$("$cc" -"$mode"_info 2> /dev/null) && [ -n "$out" ]; then
        found=1
        command_words=1
        for w in $out; do
            if [ $command_words = 1 ]; then
                case $w in
                    -*) command_words=0 ;;
                    *) continue ;;
                esac
            fi
            case $mode,$w in
                compile,-I* | compile,-D* | compile,-pthread) flags="$flags $w" ;;
                compile,*) ;;
                link,-I* | link,-D*) ;;
                link,*) flags="$flags $w" ;;
            esac
        done
    fi
fi
if [ $found = 0 ] && command -v "$cc" > /dev/null 2>&1 && command -v pkg-config > /dev/null 2>&1; then
    for pc in ompi-c mpich; do
        if pkg-config --exists "$pc" 2> /dev/null; then
            if [ "$mode" = compile ]; then
                flags=$(pkg-config --cflags "$pc")
            else
                flags=$(pkg-config --libs "$pc")
            fi
            found=1
            break
        fi
    done
fi
[ $found = 1 ] || exit 1

if [ "$mode" = link ]; then
    case $flags in
        *rpath*) ;;
        *)
            extra=
            for w in $flags; do
                case $w in
                    -L/lib | -L/lib64 | -L/usr/lib | -L/usr/lib64 | -L/lib/*-linux-gnu | -L/usr/lib/*-linux-gnu) ;;
                    -L?*) extra="$extra -Wl,-rpath,${w#-L}" ;;
                esac
            done
            flags="$flags$extra"
            ;;
    esac
fi
# A link with no flags at all still needs the library; an empty answer means
# the wrapper did not say how to link it.
if [ "$mode" = link ] && [ -z "$(echo "$flags" | tr -d ' ')" ]; then
    exit 1
fi
echo "$flags"
