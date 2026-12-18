#!/bin/bash
# Calcul 3D RANS Spalart-Allmaras, maillage v6 (couches de prismes, y+ ~ 1-2), en 2 passes (resultats dans results_3d_rans_v6/).
#   Passe 1 : ordre 1, depuis l'ecoulement libre          -> restart_p1.dat
#   Passe 2 : ordre 2 (MUSCL), repart de la passe 1       -> restart_p2.dat
# SU2 compile avec MPI (~/SU2-mpi) : le binaire precompile ~/SU2/bin/SU2_CFD est serie
# (avec mpirun -np 4 il lancait 4 copies identiques du meme calcul).
# Arret : Ctrl+C (au plus 100 iterations perdues). Relancer ./run_3d_rans_v6.sh reprend la ou on s'est arrete.
#   ./run_3d_rans_v6.sh fresh   : efface tout et repart de zero
#   NP=6 ./run_3d_rans_v6.sh    : nombre de processus MPI (defaut 8)
cd "$(dirname "$0")" || exit 1
SU2=$HOME/SU2-mpi/bin/SU2_CFD
NP=${NP:-8}
[ -x "$SU2" ] || { echo ">> $SU2 introuvable (SU2 compile avec MPI)"; exit 1; }
pgrep -x SU2_CFD > /dev/null && { echo ">> Un calcul SU2 tourne deja (pgrep -a SU2_CFD). Arret."; exit 1; }
R=results_3d_rans_v6
mkdir -p $R
if [ "$1" = "fresh" ]; then rm -f $R/restart_p*.dat $R/p1_done $R/history_p*.csv $R/*.log; fi
cd $R || exit 1

run() { mpirun -np "$NP" "$SU2" "$1" >> "$2" 2>&1; }

# ---- Passe 1
if [ ! -f p1_done ]; then
  if [ -f restart_p1.dat ]; then echo ">> Passe 1 : reprise"; sed 's/^RESTART_SOL=.*/RESTART_SOL= YES/' ../config/mach45_3d_rans_v6_p1.cfg > ../config/mach45_3d_rans_v6_p1_run.cfg
  else echo ">> Passe 1 : depuis zero ($NP processus MPI)"; cp ../config/mach45_3d_rans_v6_p1.cfg ../config/mach45_3d_rans_v6_p1_run.cfg; fi
  run ../config/mach45_3d_rans_v6_p1_run.cfg run_p1.log || { echo ">> Passe 1 interrompue ou en erreur. Relancez ./run_3d_rans_v6.sh pour reprendre."; exit 1; }
  touch p1_done
fi

# ---- Passe 2
SRC=restart_p1.dat; [ -f restart_p2.dat ] && SRC=restart_p2.dat
echo ">> Passe 2 : depart depuis $SRC ($NP processus MPI)"
sed "s/^SOLUTION_FILENAME=.*/SOLUTION_FILENAME= $SRC/" ../config/mach45_3d_rans_v6_p2.cfg > ../config/mach45_3d_rans_v6_p2_run.cfg
run ../config/mach45_3d_rans_v6_p2_run.cfg run_p2.log || { echo ">> Passe 2 interrompue ou en erreur. Relancez ./run_3d_rans_v6.sh pour reprendre."; exit 1; }
echo ">> Termine."
