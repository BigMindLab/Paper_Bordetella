#!/usr/bin/env bash
# =============================================================================
#   SignalP 6.0 en paralelo  -  archivo unico y autocontenido
#   Predice peptidos senal en un proteoma completo. Troceado, en paralelo,
#   y REANUDABLE: si se corta, se relanza igual y sigue donde quedo.
#
#   USO RAPIDO
#     1) Edita el bloque CONFIGURACION de abajo (solo las dos primeras lineas).
#     2) chmod +x signalp_pipeline.sh
#     3) ./signalp_pipeline.sh
#
#   O sin editar nada, pasandole todo por argumentos:
#     ./signalp_pipeline.sh -i proteoma.faa -o resultados/
#
#   Ver la guia de interpretacion de resultados sin correr nada:
#     ./signalp_pipeline.sh -g
# =============================================================================
set -uo pipefail

# =============================================================================
# =                            C O N F I G U R A C I O N                      =
# =                                                                           =
# =   Edita lo de aqui abajo. Todo se puede sobrescribir con argumentos.      =
# =============================================================================

# --- (1) EL ARCHIVO DE ENTRADA -----------------------------------------------
#     Tu proteoma en FASTA de aminoacidos. Ruta absoluta o relativa.
#     Tambien: -i /ruta/al/archivo.faa
INPUT="proteoma.faa"

# --- (2) DONDE SE GUARDAN LOS RESULTADOS -------------------------------------
#     Se crea si no existe. Las predicciones quedan en <salida>/final/
#     Tambien: -o /ruta/de/salida
OUTDIR="resultados_signalp"

# --- (3) CUANTOS PROCESOS A LA VEZ -------------------------------------------
#     "auto" lo calcula solo:  min(cores, (RAM_libre - reserva) / RAM_POR_JOB)
#     Pon un numero para forzarlo.  Tambien: -j 32
#     MAS JOBS = menos tiempo de reloj, mas RAM ocupada.
JOBS="auto"

# --- (4) EN CUANTOS PEDAZOS SE PARTE EL PROTEOMA -----------------------------
#     "auto" = tantos chunks como jobs, minimo 8.  Tambien: -n 32
#     OJO: mas chunks NO es mas rapido. Cada chunk recarga los 6 modelos
#     (~172 s fijos). Lo ideal es que entren todos en UNA ronda: chunks = jobs.
#     Mas chunks solo sirve para perder menos trabajo si se corta la corrida.
NCHUNKS="auto"

# --- (5) MEMORIA -------------------------------------------------------------
#     RAM_POR_JOB: cuanta RAM se le supone a cada proceso, para calcular (3).
#       Medido en 9 corridas: entre 1,83 y 2,35 GB. La domina el modelo, no el
#       tamano de tus secuencias. 3.0 deja un 22% de margen de seguridad.
#     RAM_RESERVA: RAM que se deja libre para el sistema y el cache de disco.
RAM_POR_JOB="3.0"
RAM_RESERVA="12"

# --- (6) PARAMETROS DE SIGNALP -----------------------------------------------
#     MODO:     slow-sequential = modelo completo (recomendado si te importa
#               el sitio de corte). fast = 6x mas rapido, modelo destilado,
#               bordes de region menos precisos. Requiere tenerlo instalado.
#     ORGANISMO: other = bacterias y arqueas. eukarya = SOLO eucariotas.
#               CAMBIARLO ALTERA LOS RESULTADOS.
#     LOTE:     secuencias por lote. En CPU influye poco. No lo toques sin medir.
#     HILOS:    hilos por proceso. DEJAR EN 1: con mas, los jobs se pelean por
#               los mismos cores y el rendimiento BAJA.
#     SIGNALP:  ruta al binario, si no esta en el PATH. Tambien: -s /ruta
MODO="slow-sequential"
ORGANISMO="other"
LOTE="10"
HILOS="1"
SIGNALP="signalp6"

# =============================================================================
# =                  F I N   D E   L A   C O N F I G U R A C I O N            =
# =            De aqui para abajo no hace falta tocar nada.                   =
# =============================================================================

SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"

# --- Variables de entorno, por si alguien prefiere exportarlas ---------------
MODO="${MODE:-$MODO}";            ORGANISMO="${ORGANISM:-$ORGANISMO}"
LOTE="${BSIZE:-$LOTE}";           HILOS="${THREADS:-$HILOS}"
SIGNALP="${SIGNALP_BIN:-$SIGNALP}"
RAM_POR_JOB="${RAM_PER_JOB_GB:-$RAM_POR_JOB}"
RAM_RESERVA="${RAM_RESERVE_GB:-$RAM_RESERVA}"

# =============================================================================
#  MODO WORKER - lo invoca GNU parallel una vez por chunk.
#  Se despacha antes que nada para no reentrar en el flujo principal.
# =============================================================================
if [ "${1:-}" = "--chunk" ]; then
    shift
    CHUNK="$1"; ROOT="$2"; BIN="$3"; MD="$4"; ORG="$5"; TH="$6"; BS="$7"
    NAME=$(basename "$CHUNK" .faa); OUT="$ROOT/$NAME"
    if [ -f "$OUT/.done" ]; then echo "SALTADO $NAME (ya estaba hecho)"; exit 0; fi
    rm -rf "$OUT"; mkdir -p "$OUT"
    export OMP_NUM_THREADS="$TH" MKL_NUM_THREADS="$TH" \
           OPENBLAS_NUM_THREADS="$TH" NUMEXPR_NUM_THREADS="$TH"
    /usr/bin/time -v "$BIN" \
        --fastafile "$CHUNK" --organism "$ORG" --output_dir "$OUT" \
        --format txt --mode "$MD" --bsize "$BS" \
        --torch_num_threads "$TH" --write_procs 1 \
        > "$OUT/stdout.log" 2> "$OUT/time.log"
    rc=$?
    if [ "$rc" -eq 0 ] && [ -s "$OUT/prediction_results.txt" ]; then
        touch "$OUT/.done"
        printf "LISTO %-12s  tiempo %-9s  RAM %5.2f GB\n" "$NAME" \
          "$(grep -m1 'Elapsed (wall' "$OUT/time.log" | awk '{print $NF}')" \
          "$(grep -m1 'Maximum resident' "$OUT/time.log" | awk '{print $NF/1048576}')"
    else
        echo "FALLO $NAME (codigo $rc) -> mira $OUT/time.log"
    fi
    exit $rc
fi

fusionar() {
python3 - "$INPUT" "$CHUNKOUT" "$OUTDIR/final" "$OUTDIR/calibracion.tsv" <<'PY'
import glob, os, re, sys
from collections import Counter
entrada, raiz, destino, calib = sys.argv[1:5]
ARCH = ["prediction_results.txt","output.gff3","region_output.gff3","processed_entries.fasta"]
orden = {}
with open(entrada) as fh:
    for line in fh:
        if line.startswith(">"): orden.setdefault(line[1:].rstrip("\r\n").split()[0], len(orden))
subs = sorted(d for d in glob.glob(os.path.join(raiz,"*")) if os.path.isdir(d))
if not subs: sys.exit("ERROR: no hay resultados que juntar")
hechos = [d for d in subs if os.path.exists(os.path.join(d,".done"))]
if len(hechos) < len(subs):
    print("  INCOMPLETOS (no se incluyen): " + ", ".join(os.path.basename(d) for d in subs if d not in hechos))
os.makedirs(destino, exist_ok=True)
print("  Reordeno todo al orden original de tu FASTA (los pedazos iban por longitud).")
print()
for nombre in ARCH:
    pres = [os.path.join(d,nombre) for d in hechos if os.path.exists(os.path.join(d,nombre))]
    if not pres: continue
    sal = os.path.join(destino, nombre)
    if nombre.endswith(".fasta"):
        bl = {}
        for p in pres:
            sid, buf = None, []
            for line in open(p):
                if line.startswith(">"):
                    if sid: bl[sid] = buf
                    sid, buf = line[1:].rstrip("\r\n").split()[0], [line]
                else: buf.append(line)
            if sid: bl[sid] = buf
        with open(sal,"w") as o:
            for sid in sorted(bl, key=lambda s: orden.get(s, 1<<30)): o.writelines(bl[sid])
        print(f"  {nombre:<26} {len(bl):>7} secuencias")
    else:
        cab, filas = [], []
        for k,p in enumerate(pres):
            for line in open(p):
                if line.startswith("#"):
                    if k==0: cab.append(line)
                elif line.strip(): filas.append(line)
        filas.sort(key=lambda l: orden.get(l.split("\t")[0].strip(), 1<<30))
        with open(sal,"w") as o: o.writelines(cab); o.writelines(filas)
        print(f"  {nombre:<26} {len(filas):>7} filas")

pred = os.path.join(destino,"prediction_results.txt")
if os.path.exists(pred):
    c = Counter()
    for line in open(pred):
        if not line.startswith("#") and line.strip():
            f = line.split("\t")
            if len(f)>1: c[f[1].strip()]+=1
    tot = sum(c.values())
    print("\n  -------- RESULTADO --------")
    for tipo,k in c.most_common(): print(f"  {tipo:<20}{k:>7}  ({100*k/tot:.1f}%)")
    print(f"  {'TOTAL':<20}{tot:>7}")
    pos = tot - c.get("OTHER",0)
    print(f"\n  {pos} proteinas con peptido senal de {tot} ({100*pos/tot:.1f}%)")
    if tot != len(orden):
        print(f"\n  ATENCION: {tot} predicciones para {len(orden)} secuencias de entrada")

def seg(t):
    p=[float(x) for x in t.split(":")]
    return p[0]*3600+p[1]*60+p[2] if len(p)==3 else p[0]*60+p[1]
filas=[]
for log in sorted(glob.glob(os.path.join(raiz,"*","time.log"))):
    txt=open(log,errors="ignore").read()
    w=re.search(r"Elapsed \(wall clock\).*?:\s*([\d:.]+)",txt)
    r=re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",txt)
    if w and r: filas.append((os.path.basename(os.path.dirname(log)),seg(w.group(1)),int(r.group(1))/1048576))
if filas:
    with open(calib,"w") as fh:
        fh.write("chunk\tsegundos\tram_gb\n")
        for n_,s,g in filas: fh.write(f"{n_}\t{s:.1f}\t{g:.2f}\n")
    S=[s for _,s,_ in filas]; G=[g for _,_,g in filas]
    print("\n  -------- LO QUE COSTO --------")
    print(f"  RAM por proceso : entre {min(G):.2f} y {max(G):.2f} GB")
    print(f"                    el maximo es lo que decide cuantos caben en paralelo")
    print(f"  Tiempo por pedazo: entre {min(S)/60:.1f} y {max(S)/60:.1f} min (mediana {sorted(S)[len(S)//2]/60:.1f})")
    print(f"  El mas lento suele ser el primero: paga la lectura en frio del modelo.")
    print(f"  Detalle por pedazo en: {calib}")
PY
}

# =============================================================================
#  GUIA DE INTERPRETACION (se imprime con -g y se guarda con los resultados)
# =============================================================================
guia() {
cat <<'GUIA'
===============================================================================
  GUIA RAPIDA
===============================================================================

-------------------------------------------------------------------------------
  1. QUE SIGNIFICA CADA PARAMETRO
-------------------------------------------------------------------------------

  Ejemplo:  ./signalp_pipeline.sh -i mini.faa -o prueba_v3 -j 1 -n 4

  -i mini.faa    ARCHIVO DE ENTRADA. Tu proteoma, en FASTA de aminoacidos.
                 Ruta absoluta o relativa. Es lo unico imprescindible.

  -o prueba_v3   CARPETA DE SALIDA. Se crea si no existe. Las predicciones
                 quedan dentro, en prueba_v3/final/

  -j 1           PROCESOS A LA VEZ. Cuantas copias de SignalP corren en
                 paralelo. Mas procesos = menos tiempo de reloj y mas RAM
                 ocupada: cada uno pide entre 1,8 y 2,4 GB.
                 Sin -j lo calcula solo, segun los cores y la RAM libre.

  -n 4           EN CUANTOS PEDAZOS se parte el proteoma. Cada pedazo se
                 predice entero y deja un marcador al terminar, asi que es
                 tambien la unidad de reanudacion: si la corrida se corta,
                 pierdes como mucho el pedazo a medias.
                 MAS PEDAZOS NO ES MAS RAPIDO: cada uno recarga los 6 modelos
                 (~172 s fijos). Lo ideal es que entren todos en una sola
                 ronda, es decir tantos pedazos como procesos.
                 Sin -n usa el mismo numero que -j, con un minimo de 8.

  -m             JUNTAR LOS PARCIALES que ya existan y salir, sin calcular
                 nada. Util si la corrida se corto y quieres los resultados
                 de los pedazos que si terminaron. Necesita -i y -o.

  -s /ruta       Ruta al binario signalp6, si no esta en el PATH.
  -y             No preguntar antes de empezar (para nohup y servidores).
  -g             Imprimir esta guia y salir.
  -h             Ayuda corta.

  Sin -i ni -o, usa lo que diga el bloque CONFIGURACION dentro del script.
  Si se corta la corrida, se relanza con LOS MISMOS argumentos y sigue
  donde quedo. Cada pedazo terminado queda guardado en por_chunk/ apenas
  acaba, asi que nunca se pierde mas de un pedazo. Si la interrumpes con
  Ctrl-C, junta sola lo que habia terminado antes de salir.

-------------------------------------------------------------------------------
  2. COMO SE LEE prediction_results.txt
-------------------------------------------------------------------------------

Una fila por proteina. Las columnas:

  ID                 nombre de la proteina
  Prediction         la clase ganadora
  OTHER              probabilidad de NO tener peptido senal
  SP(Sec/SPI)        peptido senal clasico, via Sec, peptidasa I
  LIPO(Sec/SPII)     lipoproteina, via Sec, peptidasa II
  TAT(Tat/SPI)       via Tat (doble arginina), peptidasa I
  TATLIPO(Tat/SPII)  lipoproteina por via Tat
  PILIN(Sec/SPIII)   pilina o pseudopilina, peptidasa III
  CS Position        donde corta, y con que probabilidad

LAS SEIS PROBABILIDADES SUMAN 1.
  Son las clases entre las que el modelo reparte su confianza, y OTHER es UNA
  DE ELLAS, no algo aparte. "Prediction" es simplemente la mayor.

EL REPARTO TE DICE DONDE ESTA LA DUDA.
  0.68 SP / 0.32 TAT   -> SI tiene peptido senal; la duda es por que via.
  0.55 OTHER / 0.45 SP -> la duda es si TIENE o no. Sale clasificada OTHER
                          por poco, y conviene mirarla antes de descartarla.

HAY DOS PROBABILIDADES INDEPENDIENTES.
  La de la clase, y la del sitio de corte ("Pr:" dentro de CS Position).
  Una proteina puede tener la clase clarisima y el corte dudoso. Si vas a
  recortar el peptido senal para analizar la proteina madura, el corte dudoso
  es el que te puede mover el extremo unos residuos.

SOLO LAS POSITIVAS LLEVAN CS Position. Las OTHER no tienen sitio de corte.

===============================================================================
GUIA
}

# =============================================================================
#  ARGUMENTOS (sobrescriben la configuracion de arriba)
# =============================================================================
SI_A_TODO=0
SOLO_FUSIONAR=0
while getopts "i:o:j:n:s:ymgh" opt; do
  case $opt in
    i) INPUT="$OPTARG" ;;   o) OUTDIR="$OPTARG" ;;
    j) JOBS="$OPTARG" ;;    n) NCHUNKS="$OPTARG" ;;
    s) SIGNALP="$OPTARG" ;; y) SI_A_TODO=1 ;;
    m) SOLO_FUSIONAR=1 ;;
    g) guia; exit 0 ;;
    h) sed -n '2,19p' "$SELF"; echo
       echo "  -i FASTA   -o salida   -j jobs   -n chunks   -s ruta/signalp6"
       echo "  -y         no preguntar antes de empezar (para nohup y servidores)"
       echo "  -m         juntar los pedazos ya terminados y salir (sin calcular nada)"
       echo "  -g         imprimir la guia de interpretacion y salir"
       exit 0 ;;
    *) echo "opcion invalida; -h para ayuda"; exit 2 ;;
  esac
done

# =============================================================================
#  MODO -m : juntar los parciales que ya existan, sin calcular nada
# =============================================================================
if [ "$SOLO_FUSIONAR" -eq 1 ]; then
    CHUNKOUT="$OUTDIR/por_chunk"
    [ -d "$CHUNKOUT" ] || { echo "No encuentro $CHUNKOUT. Revisa -o."; exit 1; }
    [ -s "$INPUT" ]    || { echo "Necesito el FASTA original para reordenar. Usa -i."; exit 1; }
    HECHOS=$(find "$CHUNKOUT" -name .done | wc -l)
    TODOS=$(find "$CHUNKOUT" -mindepth 1 -maxdepth 1 -type d | wc -l)
    echo
    echo "  Juntando lo que haya: $HECHOS pedazos terminados de $TODOS empezados."
    echo "  (los que no terminaron no se incluyen; relanza sin -m para completarlos)"
    echo
    fusionar
    guia > "$OUTDIR/COMO_LEER_LOS_RESULTADOS.txt"
    echo
    echo "  Resultados parciales en: $OUTDIR/final/"
    exit 0
fi

# =============================================================================
#  1. COMPROBACIONES
# =============================================================================
echo
echo "==============================================================="
echo "  PASO 1/5  -  Comprobando que este todo lo necesario"
echo "==============================================================="
fallo=0
if [ ! -s "$INPUT" ]; then
    echo "  [NO]  no encuentro el FASTA de entrada: $INPUT"
    echo "        edita la linea INPUT= del bloque CONFIGURACION, o usa -i"
    fallo=1
elif [ "$(grep -c '^>' "$INPUT")" -eq 0 ]; then
    echo "  [NO]  '$INPUT' existe pero no tiene ninguna secuencia FASTA"
    echo "        (ninguna linea empieza por '>'; revisa que sea el archivo correcto)"
    fallo=1
else
    echo "  [ok]  entrada: $INPUT  ($(grep -c '^>' "$INPUT") secuencias)"
fi
if command -v "$SIGNALP" >/dev/null; then
    echo "  [ok]  signalp6: $("$SIGNALP" --version 2>&1 | head -1)"
else
    echo "  [NO]  no encuentro '$SIGNALP'"
    echo "        activa el entorno (conda activate signalp6) o usa -s /ruta/al/binario"
    fallo=1
fi
for prog in parallel python3; do
    if command -v $prog >/dev/null; then echo "  [ok]  $prog"
    else echo "  [NO]  falta $prog"; fallo=1; fi
done
if [ -x /usr/bin/time ]; then echo "  [ok]  /usr/bin/time (hace falta para medir la RAM)"
else echo "  [NO]  falta /usr/bin/time  ->  instala el paquete 'time'"; fallo=1; fi
if [ -x "$SELF" ]; then echo "  [ok]  permiso de ejecucion"
else echo "  [NO]  falta: chmod +x $SELF"; fallo=1; fi
[ "$fallo" -eq 0 ] || { echo; echo "  Corrige lo marcado [NO] y vuelve a lanzarlo."; exit 1; }

# =============================================================================
#  2. CUANTOS JOBS Y CUANTOS CHUNKS
# =============================================================================
CORES=$(nproc)
RAM_MB=$(free -m | awk '/^Mem:/{print $7}')
if [ "$JOBS" = "auto" ]; then
    JOBS=$(python3 -c "print(max(1, min($CORES, int(($RAM_MB/1024 - $RAM_RESERVA) // $RAM_POR_JOB))))")
    AUTO_J=" (calculado automaticamente)"
else AUTO_J=" (fijado a mano)"; fi
[ "$NCHUNKS" = "auto" ] && { NCHUNKS=$(( JOBS > 8 ? JOBS : 8 )); AUTO_N=" (= jobs, minimo 8)"; } || AUTO_N=" (fijado a mano)"

RESIDUOS=$(awk '/^>/{next}{n+=length($0)}END{print n+0}' "$INPUT")
NSEQ=$(grep -c '^>' "$INPUT")

echo
echo "==============================================================="
echo "  PASO 2/5  -  Plan de la corrida"
echo "==============================================================="
python3 - "$CORES" "$RAM_MB" "$JOBS" "$NCHUNKS" "$RESIDUOS" "$NSEQ" "$RAM_POR_JOB" "$RAM_RESERVA" <<'PY'
import math, sys
cores, ram_mb, jobs, nch, res, nseq, ram_job, reserva = (
    int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
    int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7]), float(sys.argv[8]))
print(f"  Esta maquina        : {cores} cores, {ram_mb/1024:.1f} GB de RAM libre")
print(f"  El proteoma         : {nseq} secuencias, {res} residuos")
print()
print(f"  Procesos a la vez   : {jobs}")
print(f"  Pedazos (chunks)    : {nch}")
print(f"  Rondas              : {math.ceil(nch/jobs)}  (los chunks que no caben esperan turno)")
print()
libre = ram_mb/1024
print(f"  RAM que va a ocupar : ~{jobs*ram_job:.0f} GB  ({jobs} procesos x {ram_job} GB)")
print(f"                        de {libre:.1f} GB libres en esta maquina")
if reserva >= libre:
    print(f"  Nota: la reserva configurada ({reserva:.0f} GB) es mayor que la RAM libre,")
    print(f"        asi que el calculo automatico se queda en 1 proceso. En una maquina")
    print(f"        chica baja RAM_RESERVA (p.ej. a 2) o fija los procesos con -j.")
else:
    print(f"                        quedan {libre - jobs*ram_job:.1f} GB sin usar")
seg = math.ceil(nch/jobs) * (172 + (res/nch)/112)
h, m = divmod(int(seg/60), 60)
print(f"  Tiempo estimado     : ~{h} h {m} min" if h else f"  Tiempo estimado     : ~{m} min")
print(f"                        (formula: 172 s fijos por chunk + residuos/112)")
if jobs > nch:
    print(f"\n  AVISO: hay mas procesos ({jobs}) que pedazos ({nch}); {jobs-nch} se quedan sin trabajo.")
if jobs*ram_job > ram_mb/1024:
    print(f"\n  AVISO: el plan pide mas RAM de la que hay libre. Baja -j.")
PY

if [ -t 0 ] && [ "$SI_A_TODO" -eq 0 ]; then
    echo
    read -r -p "  Empezar? [s/N] " resp
    case "$resp" in s|S|y|Y|si|SI|Si) ;; *) echo "  Cancelado."; exit 0 ;; esac
fi

mkdir -p "$OUTDIR"; CHUNKDIR="$OUTDIR/chunks"; CHUNKOUT="$OUTDIR/por_chunk"; mkdir -p "$CHUNKOUT"

# =============================================================================
#  3. PARTICION
# =============================================================================
echo
echo "==============================================================="
echo "  PASO 3/5  -  Partiendo el proteoma en $NCHUNKS pedazos"
echo "==============================================================="
HUELLA="$OUTDIR/.input.md5"; MD5=$(md5sum "$INPUT" | awk '{print $1}')
if [ -d "$CHUNKDIR" ] && [ -f "$HUELLA" ] && [ "$(cat "$HUELLA")" = "$MD5" ]; then
    echo "  Reanudando: reuso los $(ls "$CHUNKDIR"/*.faa 2>/dev/null | wc -l) pedazos de la corrida anterior."
else
    if [ -d "$CHUNKDIR" ]; then
        echo "  El archivo de entrada cambio desde la ultima vez."
        echo "  Borro los pedazos y resultados viejos para no mezclarlos."
        rm -rf "$CHUNKDIR" "$CHUNKOUT"; mkdir -p "$CHUNKOUT"
    fi
    echo "  Ordeno las secuencias por longitud y corto en bloques de carga pareja."
    echo "  (SignalP rellena cada lote hasta su secuencia mas larga: mezclar"
    echo "   longitudes computaria posiciones vacias. Ordenando, el relleno baja a ~2%.)"
    echo
    python3 - "$INPUT" "$NCHUNKS" "$CHUNKDIR" "$LOTE" <<'PY' || exit 1
import os, sys
entrada, n, outdir, bsize = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
recs, h, seq = [], None, []
with open(entrada) as fh:
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if h is not None: recs.append((h, "".join(seq)))
            h, seq = line[1:], []
        elif line.strip(): seq.append(line.strip())
if h is not None: recs.append((h, "".join(seq)))
if not recs: sys.exit("ERROR: el FASTA no tiene secuencias")
n = min(n, len(recs)); os.makedirs(outdir, exist_ok=True)
recs.sort(key=lambda t: len(t[1]))
objetivo = sum(len(s) for _, s in recs) / n
bins, cur, acc = [], [], 0
for h, s in recs:
    cur.append((h, s)); acc += len(s)
    if acc >= objetivo and len(bins) < n - 1: bins.append(cur); cur, acc = [], 0
bins.append(cur)
def relleno(L): return sum(len(L[i:i+bsize])*max(L[i:i+bsize]) for i in range(0,len(L),bsize))
w = max(2, len(str(n)))
print(f"  {'pedazo':<14}{'seqs':>7}{'residuos':>10}{'largo min-max':>16}{'relleno':>9}")
cargas, tt, rt = [], 0, 0
for i, items in enumerate(bins, 1):
    name = f"c{i:0{w}d}.faa"
    with open(os.path.join(outdir, name), "w") as out:
        for h, s in items:
            out.write(f">{h}\n")
            for k in range(0, len(s), 60): out.write(s[k:k+60] + "\n")
    L = [len(s) for _, s in items]; res, tok = sum(L), relleno(L)
    cargas.append(res); tt += tok; rt += res
    print(f"  {name:<14}{len(items):>7}{res:>10}{f'{min(L)}-{max(L)}':>16}{100*(tok-res)/tok:>8.1f}%")
print(f"\n  {len(recs)} secuencias, {rt} residuos repartidos en {n} pedazos")
print(f"  desbalance entre pedazos: {100*(max(cargas)-min(cargas))/max(cargas):.1f}%  (cuanto menos, mejor)")
PY
    echo "$MD5" > "$HUELLA"
fi

# =============================================================================
#  4. CORRIDA
# =============================================================================
echo
echo "==============================================================="
echo "  PASO 4/5  -  Corriendo SignalP  ($JOBS a la vez)"
echo "==============================================================="
echo "  Cada pedazo imprime su tiempo y su RAM al terminar."
echo "  El PRIMERO de cada proceso tarda 2-4 min mas: lee del disco los 9,2 GB"
echo "  de pesos del modelo. Los siguientes ya los encuentran en cache."
echo "  Si se corta, relanza el MISMO comando: sigue donde quedo."
echo
interrumpida() {
    trap - INT TERM
    echo; echo "  ---------------------------------------------------------------"
    echo "  Interrumpida. Junto los pedazos que alcanzaron a terminar."
    echo "  ---------------------------------------------------------------"
    fusionar 2>/dev/null
    guia > "$OUTDIR/COMO_LEER_LOS_RESULTADOS.txt" 2>/dev/null
    echo
    echo "  Resultados parciales en: $OUTDIR/final/"
    echo "  Para continuar donde quedo, relanza el MISMO comando."
    exit 130
}
trap interrumpida INT TERM

T0=$(date +%s)
find "$CHUNKDIR" -name '*.faa' | sort | \
  parallel -j "$JOBS" --joblog "$OUTDIR/joblog.tsv" --bar \
    "$SELF" --chunk {} "$CHUNKOUT" "$SIGNALP" "$MODO" "$ORGANISMO" "$HILOS" "$LOTE"
T1=$(date +%s)
trap - INT TERM
TOTAL=$(find "$CHUNKDIR" -name '*.faa' | wc -l); LISTOS=$(find "$CHUNKOUT" -name .done | wc -l)
echo
echo "  pedazos completos: $LISTOS de $TOTAL   |   tardo $(( (T1-T0)/60 )) min $(( (T1-T0)%60 )) s"
[ "$LISTOS" -lt "$TOTAL" ] && \
  echo "  FALLARON $((TOTAL-LISTOS)). Relanza el mismo comando y reintenta solo esos."

# =============================================================================
#  5. FUSION Y RESUMEN
# =============================================================================
echo
echo "==============================================================="
echo "  PASO 5/5  -  Juntando resultados"
echo "==============================================================="
fusionar

guia > "$OUTDIR/COMO_LEER_LOS_RESULTADOS.txt"

echo
echo "==============================================================="
echo "  TERMINADO"
echo "==============================================================="
echo "  Resultados      : $OUTDIR/final/prediction_results.txt"
echo "  Como leerlos    : $OUTDIR/COMO_LEER_LOS_RESULTADOS.txt"
echo "                    (o ejecuta: $(basename "$SELF") -g)"
echo "  Tiempos y RAM   : $OUTDIR/calibracion.tsv"
echo
echo "  Para ver solo las proteinas con peptido senal:"
echo "    awk -F'\\t' '!/^#/ && NF>1 && \$2!=\"OTHER\"' $OUTDIR/final/prediction_results.txt"
echo
