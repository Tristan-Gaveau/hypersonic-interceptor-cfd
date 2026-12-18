#!/bin/bash
# Calcul 3D EULER INSTATIONNAIRE (depart impulsif), maillage v5, resultats dans results_3d_unsteady_v5/
#   250 pas de temps de 10 microsecondes = 2,5 ms de vol ; un fichier flow_000NN.vtu par pas (pour la video).
#   Duree estimee : environ 1 h a 1 h 30 avec 4 processus. Place disque : environ 7 Go.
# Arret : Ctrl+C. Relancer ./run_3d_euler_v5_unsteady.sh reprend au dernier pas de temps ecrit.
#   ./run_3d_euler_v5_unsteady.sh fresh   : efface tout et repart de zero
cd "$(dirname "$0")" || exit 1
R=results_3d_unsteady_v5
mkdir -p $R
if [ "$1" = "fresh" ]; then rm -f $R/restart_*.dat $R/flow_*.vtu $R/surface_*.vtu $R/history_unsteady*.csv $R/run*.log; fi
cd $R || exit 1
CFG=../config/mach45_3d_euler_v5_unsteady.cfg
RUN=../config/mach45_3d_euler_v5_unsteady_run.cfg

# dernier pas de temps ecrit (restart_00042.dat -> 42)
LAST=$(ls restart_*.dat 2>/dev/null | sed 's/restart_0*\([0-9]*\)\.dat/\1/' | sort -n | tail -1)
if [ -n "$LAST" ] && [ "$LAST" -ge 2 ]; then
  # ordre 2 en temps : SU2 relit les pas RESTART_ITER-1 et RESTART_ITER-2, on refait donc le dernier pas (fichier peut-etre incomplet)
  echo ">> Reprise : on refait le pas $LAST (relit les pas $((LAST-2)) et $((LAST-1)))"
  sed -e 's/^RESTART_SOL=.*/RESTART_SOL= YES/' -e "s/^RESTART_SOL= YES/RESTART_SOL= YES\nRESTART_ITER= $LAST/" $CFG > $RUN
  LOG=run_from_$LAST.log
else
  echo ">> Depart impulsif depuis l'ecoulement libre"
  cp $CFG $RUN
  rm -f restart_*.dat flow_*.vtu surface_*.vtu
  LOG=run.log
fi
echo ">> Suivi : tail -f ~/hypersonic-flow-simulation/$R/history_unsteady*.csv"
mpirun -np 4 SU2_CFD $RUN >> $LOG 2>&1 || { echo ">> Calcul interrompu ou en erreur. Relancez ./run_3d_euler_v5_unsteady.sh pour reprendre."; exit 1; }
echo ">> Termine."
