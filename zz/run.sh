mkdir -p a; gh run download 52897908153 -R stansfeldlab/stansfeldlab.github.io -D a -n build-38ki-dppc
cat a/command.txt | sed 's/^/RR c /'; sed -n '608,722p' a/trial.log | sed 's/^/RR L /'
find a -type f | head -60 | sed 's/^/RR f /'
