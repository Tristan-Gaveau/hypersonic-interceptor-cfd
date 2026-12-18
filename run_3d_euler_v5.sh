#!/bin/bash
# Calcul 3D EULER (non visqueux), maillage v5 (farfield corrige + arete du culot raffinee), en 2 passes (resultats dans results_3d_euler_v5/).
#   Passe 1 : ordre 1, CFL max 5, depuis zero (stable)  -> restart_p1.dat
#   Passe 2 : ordre 2, repart de la passe 1             -> restart_p2.dat
# Arret : Ctrl+C (au plus 100 iterations perdues). Relancer ./run_3d_euler_v5.sh reprend la ou on s'est arrete.
#   ./run_3d_euler_v5.sh fresh   : efface tout et repart de zero
cd "$(dirname "$0")" || exit 1
mkdir -p results_3d_euler_v5
R=results_3d_euler_v5
if [ "$1" = "fresh" ]; then rm -f $R/restart_p*.dat $R/p1_done $R/history_p*.csv $R/*.log; fi
cd $R || exit 1

run() { mpirun -np 4 SU2_CFD "$1" >> "$2" 2>&1; }

# ---- Passe 1
if [ ! -f p1_done ]; then
  if [ -f restart_p1.dat ]; then echo ">> Passe 1 : reprise"; sed 's/^RESTART_SOL=.*/RESTART_SOL= YES/' ../config/mach45_3d_euler_v5_p1.cfg > ../config/mach45_3d_euler_v5_p1_run.cfg
  else echo ">> Passe 1 : depuis zero"; cp ../config/mach45_3d_euler_v5_p1.cfg ../config/mach45_3d_euler_v5_p1_run.cfg; fi
  run ../config/mach45_3d_euler_v5_p1_run.cfg run_p1.log || { echo ">> Passe 1 interrompue ou en erreur. Relancez ./run_3d_euler_v5.sh pour reprendre."; exit 1; }
  touch p1_done
fi

# ---- Passe 2
SRC=restart_p1.dat; [ -f restart_p2.dat ] && SRC=restart_p2.dat
echo ">> Passe 2 : depart depuis $SRC"
sed "s/^SOLUTION_FILENAME=.*/SOLUTION_FILENAME= $SRC/" ../config/mach45_3d_euler_v5_p2.cfg > ../config/mach45_3d_euler_v5_p2_run.cfg
run ../config/mach45_3d_euler_v5_p2_run.cfg run_p2.log || { echo ">> Passe 2 interrompue ou en erreur. Relancez ./run_3d_euler_v5.sh pour reprendre."; exit 1; }
echo ">> Termine."
