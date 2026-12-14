#!/usr/bin/env bash
# =============================================================================
#   TOPCONS2 en paralelo  -  archivo unico y autocontenido
#   Predice topologia de proteinas de membrana sobre un proteoma completo.
#   Troceado, en paralelo, y REANUDABLE: si se corta, se relanza igual.
#
#   ANTES DE CORRER, REVISA ESTAS CUATRO LINEAS DEL BLOQUE CONFIGURACION:
#     CONTENEDOR          el nombre con el que levantaste el contenedor
#     BASE_DATOS          donde esta la base de 93 GB, ruta del HOST
#     MONTAJE_HOST        la mitad izquierda del -v con el que lo levantaste
#     MONTAJE_CONTENEDOR  la mitad derecha de ese mismo -v
#
#   PASOS
#     1) chmod +x topcons2_pipeline.sh
#     2) ./topcons2_pipeline.sh -c -i muestra.faa -o prueba
#        ^ SOLO COMPRUEBA la instalacion y sale. No calcula nada.
#          Empieza siempre por aqui.
#     3) ./topcons2_pipeline.sh -i muestra.faa -o prueba -j 4
#        ^ corrida de prueba con pocas secuencias, para medir
#     4) mira prueba/calibracion.tsv, ajusta -j, y lanza la corrida real
#
#   ./topcons2_pipeline.sh -g     guia completa de parametros y de la salida
#
#   AVISO: a diferencia del pipeline de SignalP, este NO viene calibrado.
#   TOPCONS2 corre busqueda de homologia contra uniref90, asi que su coste
#   depende de cuantos homologos encuentre cada proteina, no de su longitud.
#   Los numeros de RAM y tiempo los mide el propio script en cada corrida y
#   los deja en calibracion.tsv. Usa la primera corrida (con -i una muestra
#   pequena) para fijar -j y -n.
# =============================================================================
set -uo pipefail

# =============================================================================
# =                            C O N F I G U R A C I O N                      =
# =============================================================================

# --- (1) ENTRADA Y SALIDA ----------------------------------------------------
INPUT="proteoma.faa"
OUTDIR="resultados_topcons2"

# --- (2) COMO SE INVOCA TOPCONS2 ---------------------------------------------
#     Elige UNO segun lo que haya en el servidor:
#       native       run_topcons2.sh instalado directamente
#       singularity  imagen .img o .sif  (lo habitual en clusteres: Docker
#                    necesita root, Singularity no)
#       docker       contenedor ya levantado con -d --name
LANZADOR="docker"        # este servidor no tiene Singularity

#     Rutas segun el lanzador elegido:
TOPCONS_SH="/app/topcons2/run_topcons2.sh"   # ruta DENTRO del contenedor,
                                             # o ruta real si LANZADOR=native
IMAGEN="topcons2.img"                        # solo singularity
CONTENEDOR="topcons2"                        # solo docker
BASE_DATOS="/nfs1/topcons2_database"         # la base, RUTA DEL HOST
SCRATCH="/scratch"                           # solo singularity

# --- (2b) SOLO PARA DOCKER: traduccion de rutas ------------------------------
#     ESTO ES IMPRESCINDIBLE Y FACIL DE PASAR POR ALTO.
#     El script corre en el HOST, pero "docker exec" ejecuta DENTRO del
#     contenedor, donde las rutas son OTRAS. Si el contenedor se levanto con
#
#         -v /nfs1/BDT/topcons2_work:/scratch
#
#     entonces el mismo archivo es, para el host,
#         /nfs1/BDT/topcons2_work/chunks/c01.faa
#     y para el contenedor
#         /scratch/chunks/c01.faa
#
#     Pon aqui las DOS MITADES de ese -v y el script traduce solo.
#     El FASTA de entrada y el directorio de salida TIENEN que estar debajo
#     de MONTAJE_HOST, o el contenedor no los vera.
MONTAJE_HOST="/nfs1/BDT/topcons2_work"
MONTAJE_CONTENEDOR="/scratch"

# --- (3) PARALELISMO ---------------------------------------------------------
#     SIN CALIBRAR. Empieza conservador y sube con los datos de calibracion.tsv
JOBS="4"
NCHUNKS="auto"        # auto = igual que JOBS, minimo 4

# --- (4) MEMORIA -------------------------------------------------------------
#     RAM_POR_JOB es una SUPOSICION hasta que midas: la busqueda de homologia
#     puede pedir bastante. Tras la primera corrida, mira la columna ram_gb de
#     calibracion.tsv y ajusta este valor.
RAM_POR_JOB="4.0"
RAM_RESERVA="8"

# =============================================================================
# =                  F I N   D E   L A   C O N F I G U R A C I O N            =
# =============================================================================

SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"


# =============================================================================
#  MODO WORKER - lo invoca GNU parallel una vez por pedazo
# =============================================================================
if [ "${1:-}" = "--chunk" ]; then
    shift
    CHUNK="$1"; ROOT="$2"; LANZADOR="$3"; TOPCONS_SH="$4"
    IMAGEN="$5"; CONTENEDOR="$6"; BASE_DATOS="$7"; SCRATCH="$8"
    MONTAJE_HOST="$9"; MONTAJE_CONTENEDOR="${10}"
    NAME=$(basename "$CHUNK" .faa); OUT="$ROOT/$NAME"
    if [ -f "$OUT/.done" ]; then echo "SALTADO $NAME (ya estaba hecho)"; exit 0; fi
    rm -rf "$OUT"; mkdir -p "$OUT"

    # Cada lanzador es un solo comando, asi que /usr/bin/time -v lo envuelve
    # directamente. Sin trucos de bash: todo va entre comillas y una ruta con
    # espacios no rompe nada.
    DIR_CHUNK=$(cd "$(dirname "$CHUNK")" && pwd)
    DIR_OUT=$(cd "$(dirname "$OUT")" && pwd)
    case "$LANZADOR" in
      native)
        /usr/bin/time -v "$TOPCONS_SH" "$CHUNK" -outpath "$OUT" \
            > "$OUT/stdout.log" 2> "$OUT/time.log" ;;
      singularity)
        /usr/bin/time -v singularity exec \
            -B "$BASE_DATOS:$BASE_DATOS" -B "$SCRATCH:$SCRATCH" \
            -B "$DIR_CHUNK:$DIR_CHUNK" -B "$DIR_OUT:$DIR_OUT" \
            "$IMAGEN" "$TOPCONS_SH" "$CHUNK" -outpath "$OUT" \
            > "$OUT/stdout.log" 2> "$OUT/time.log" ;;
      docker)
        # Traduce las rutas del host a las que ve el contenedor
        CHUNK_C="${CHUNK/#$MONTAJE_HOST/$MONTAJE_CONTENEDOR}"
        OUT_C="${OUT/#$MONTAJE_HOST/$MONTAJE_CONTENEDOR}"
        if [ "$CHUNK_C" = "$CHUNK" ] || [ "$OUT_C" = "$OUT" ]; then
            echo "FALLO $NAME: las rutas no cuelgan de MONTAJE_HOST ($MONTAJE_HOST)." \
                 "El contenedor no las puede ver." | tee "$OUT/time.log"
            exit 1
        fi
        /usr/bin/time -v docker exec --user user "$CONTENEDOR" \
            "$TOPCONS_SH" "$CHUNK_C" -outpath "$OUT_C" \
            > "$OUT/stdout.log" 2> "$OUT/time.log" ;;
      *)
        echo "LANZADOR desconocido: $LANZADOR" > "$OUT/time.log" ;;
    esac
    rc=$?

    # TOPCONS2 escribe query.result.txt con las predicciones y, aparte,
    # query.result.txt.unfinished.fa con las secuencias que NO terminaron.
    # Que existan secuencias sin terminar es esperable aqui, al reves que
    # en SignalP: por eso se cuentan y se reportan.
    if [ "$rc" -eq 0 ] && [ -s "$OUT/query.result.txt" ]; then
        touch "$OUT/.done"
        SINACABAR=$(grep -c '^>' "$OUT/query.result.txt.unfinished.fa" 2>/dev/null || echo 0)
        printf "LISTO %-12s  tiempo %-9s  RAM %5.2f GB  sin terminar: %s\n" "$NAME" \
          "$(grep -m1 'Elapsed (wall' "$OUT/time.log" | awk '{print $NF}')" \
          "$(grep -m1 'Maximum resident' "$OUT/time.log" | awk '{print $NF/1048576}')" \
          "$SINACABAR"
    else
        echo "FALLO $NAME (codigo $rc) -> mira $OUT/time.log y $OUT/stdout.log"
    fi
    exit $rc
fi

# =============================================================================
#  FUSION
# =============================================================================
fusionar() {
python3 - "$INPUT" "$CHUNKOUT" "$OUTDIR/final" "$OUTDIR/calibracion.tsv" <<'PY'
import glob, os, re, sys
entrada, raiz, destino, calib = sys.argv[1:5]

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

# --- query.result.txt: se CONCATENA en orden de pedazo -----------------------
# No lo reordeno por proteina a proposito: su formato por bloques no esta
# verificado, y partirlo mal corromperia los resultados en silencio.
partes = [os.path.join(d,"query.result.txt") for d in hechos
          if os.path.exists(os.path.join(d,"query.result.txt"))]
if partes:
    with open(os.path.join(destino,"query.result.txt"),"w") as o:
        for p in partes:
            o.write(open(p, errors="ignore").read())
            if not o.tell() or True: o.write("\n")
    print(f"  query.result.txt           concatenado de {len(partes)} pedazos")

# --- Los FASTA si se reordenan al orden original -----------------------------
def juntar_fasta(nombre, etiqueta):
    pres = [os.path.join(d,nombre) for d in hechos if os.path.exists(os.path.join(d,nombre))]
    bl = {}
    for p in pres:
        sid, buf = None, []
        for line in open(p, errors="ignore"):
            if line.startswith(">"):
                if sid: bl[sid] = buf
                sid, buf = line[1:].rstrip("\r\n").split()[0], [line]
            elif sid is not None: buf.append(line)
        if sid: bl[sid] = buf
    if pres:
        with open(os.path.join(destino,nombre),"w") as o:
            for sid in sorted(bl, key=lambda s: orden.get(s, 1<<30)): o.writelines(bl[sid])
        print(f"  {nombre:<26} {len(bl):>7} {etiqueta}")
    return len(bl)

n_ok = juntar_fasta("query.result.txt.fa", "secuencias con prediccion")
n_no = juntar_fasta("query.result.txt.unfinished.fa", "secuencias SIN TERMINAR")

print("\n  -------- RESULTADO --------")
print(f"  secuencias de entrada      : {len(orden)}")
print(f"  con prediccion             : {n_ok}")
print(f"  sin terminar               : {n_no}")
falta = len(orden) - n_ok - n_no
if falta > 0:
    print(f"  NO APARECEN EN NINGUN LADO : {falta}  <-- revisa los pedazos incompletos")
if n_no:
    print(f"\n  Las que no terminaron estan en final/query.result.txt.unfinished.fa")
    print(f"  Se pueden reintentar pasando ese archivo como -i de una corrida aparte.")

# --- Calibracion -------------------------------------------------------------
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
    print("\n  -------- LO QUE COSTO (usalo para ajustar -j) --------")
    print(f"  RAM por proceso  : entre {min(G):.2f} y {max(G):.2f} GB")
    print(f"                     pon RAM_POR_JOB algo por encima del maximo")
    print(f"  Tiempo por pedazo: entre {min(S)/60:.1f} y {max(S)/60:.1f} min (mediana {sorted(S)[len(S)//2]/60:.1f})")
    if max(S) > 3*min(S):
        print(f"  Desbalance alto: el coste de TOPCONS2 no es proporcional a los")
        print(f"  residuos, asi que repartir por residuos puede no ser lo mejor aqui.")
    print(f"  Detalle por pedazo en: {calib}")
PY
}

# =============================================================================
#  GUIA
# =============================================================================
guia() {
cat <<'GUIA'
===============================================================================
  GUIA RAPIDA  -  pipeline de TOPCONS2
===============================================================================

-------------------------------------------------------------------------------
  1. QUE SIGNIFICA CADA PARAMETRO
-------------------------------------------------------------------------------

  Ejemplo:  ./topcons2_pipeline.sh -i muestra.faa -o prueba -j 4 -n 4

  -i muestra.faa  ARCHIVO DE ENTRADA, FASTA de aminoacidos.

  -o prueba       CARPETA DE SALIDA. Los resultados quedan en prueba/final/

  -j 4            PROCESOS A LA VEZ. OJO: aqui no hay un numero calibrado.
                  TOPCONS2 corre busqueda de homologia contra uniref90, que
                  pide bastante RAM y mucho disco. Empieza en 4, mira la
                  columna ram_gb de calibracion.tsv y sube desde ahi.

  -n 4            EN CUANTOS PEDAZOS se parte el proteoma. Tambien es la
                  unidad de reanudacion. Sin -n usa el mismo numero que -j.

  -y              No preguntar antes de empezar (para nohup y colas).
  -m              Juntar los pedazos ya terminados y salir, sin calcular.
  -g              Imprimir esta guia y salir.
  -h              Ayuda corta.

  El LANZADOR (native / singularity / docker) y las rutas de la base de datos
  se editan en el bloque CONFIGURACION, arriba del script.

  CON DOCKER, OJO CON LAS RUTAS. El script corre en el host y "docker exec"
  ejecuta dentro del contenedor, donde las rutas son otras. En el bloque
  CONFIGURACION hay que poner las dos mitades del -v con el que se levanto
  el contenedor (MONTAJE_HOST y MONTAJE_CONTENEDOR), y tanto el FASTA de
  entrada como el directorio de salida tienen que colgar de MONTAJE_HOST.
  El script lo comprueba antes de empezar y avisa si no es asi.

  Si se corta, se relanza con LOS MISMOS argumentos y sigue donde quedo.

-------------------------------------------------------------------------------
  2. PUESTA EN MARCHA (una sola vez)
-------------------------------------------------------------------------------

  a) La base de datos, 93 GB comprimidos, ~300 GB de pico al descomprimir.
     NO la pongas en /, que suele ir justo de espacio.

       cd /nfs1
       wget https://topcons.net/static/download/topcons2_database.zip
       unzip topcons2_database.zip

  b) La imagen:

       docker pull nanjiang/topcons2

  c) El contenedor, levantado y dejado corriendo. Las dos cosas que monta
     son la base de datos y el directorio de trabajo:

       docker run -e USER_ID=$(id -u "$USER")          -v /nfs1/topcons2_database:/data/topcons2_database          -v /nfs1/BDT/topcons2_work:/scratch          -it --name topcons2 -d nanjiang/topcons2

     La base se monta como /data/topcons2_database (ruta interna) aunque en
     el host este en /nfs1: la imagen espera encontrarla ahi.

     COMPRUEBA QUE SIGUE VIVO:

       docker ps

     Si no aparece, el contenedor se murio al arrancar y hay que revisarlo
     antes de seguir.

  d) Pon el FASTA bajo /nfs1/BDT/topcons2_work y comprueba la instalacion:

       ./topcons2_pipeline.sh -c -i /nfs1/BDT/topcons2_work/muestra.faa                                  -o /nfs1/BDT/topcons2_work/prueba

-------------------------------------------------------------------------------
  3. QUE PRODUCE
-------------------------------------------------------------------------------

  final/query.result.txt
      Las predicciones de TOPCONS2, concatenadas de todos los pedazos.
      NO esta reordenado al orden original del FASTA, a proposito: el formato
      por bloques de este archivo no se verifico, y trocearlo mal corromperia
      los resultados sin avisar. Si hace falta ordenarlo, primero hay que
      mirar un archivo real.

  final/query.result.txt.fa
      Las secuencias que SI obtuvieron prediccion, en el orden original.

  final/query.result.txt.unfinished.fa
      Las secuencias que NO terminaron, en el orden original.
      A DIFERENCIA DE SIGNALP, aqui es esperable que algunas fallen.
      Se pueden reintentar pasando este mismo archivo como -i.

  calibracion.tsv   tiempo y RAM de cada pedazo, medidos en esa corrida
  joblog.tsv        registro de GNU parallel
  por_chunk/        salidas sin juntar, con el time.log y el stdout.log

-------------------------------------------------------------------------------
  4. LO QUE ESTE PIPELINE NO HACE TODAVIA
-------------------------------------------------------------------------------

  No extrae campos por proteina (numero de helices transmembrana, cadena de
  topologia, posicion del peptido senal). Para eso hay que ver un
  query.result.txt real y escribir el parser sobre el formato de verdad.

===============================================================================
GUIA
}

# =============================================================================
#  ARGUMENTOS
# =============================================================================
SI_A_TODO=0; SOLO_FUSIONAR=0; SOLO_COMPROBAR=0
while getopts "i:o:j:n:ymcgh" opt; do
  case $opt in
    i) INPUT="$OPTARG" ;;  o) OUTDIR="$OPTARG" ;;
    j) JOBS="$OPTARG" ;;   n) NCHUNKS="$OPTARG" ;;
    y) SI_A_TODO=1 ;;      m) SOLO_FUSIONAR=1 ;;
    c) SOLO_COMPROBAR=1 ;;
    g) guia; exit 0 ;;
    h) sed -n '2,20p' "$SELF"; echo
       echo "  -i FASTA  -o salida  -j jobs  -n pedazos  -y sin preguntar"
       echo "  -c SOLO comprobar la instalacion y salir (empieza por aqui)"
       echo "  -m juntar parciales y salir    -g guia completa"
       exit 0 ;;
    *) echo "opcion invalida; -h para ayuda"; exit 2 ;;
  esac
done

if [ "$SOLO_FUSIONAR" -eq 1 ]; then
    CHUNKOUT="$OUTDIR/por_chunk"
    [ -d "$CHUNKOUT" ] || { echo "No encuentro $CHUNKOUT. Revisa -o."; exit 1; }
    [ -s "$INPUT" ]    || { echo "Necesito el FASTA original. Usa -i."; exit 1; }
    echo; echo "  Juntando lo que haya terminado."; echo
    fusionar; guia > "$OUTDIR/COMO_LEER_LOS_RESULTADOS.txt"
    echo; echo "  Resultados parciales en: $OUTDIR/final/"; exit 0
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
    echo "  [NO]  no encuentro el FASTA: $INPUT   (edita INPUT= o usa -i)"; fallo=1
elif [ "$(grep -c '^>' "$INPUT")" -eq 0 ]; then
    echo "  [NO]  '$INPUT' no tiene ninguna secuencia FASTA"; fallo=1
else
    echo "  [ok]  entrada: $INPUT  ($(grep -c '^>' "$INPUT") secuencias)"
fi

case "$LANZADOR" in
  native)
    if [ -x "$TOPCONS_SH" ]; then echo "  [ok]  run_topcons2.sh: $TOPCONS_SH"
    else echo "  [NO]  no encuentro o no es ejecutable: $TOPCONS_SH"; fallo=1; fi ;;
  singularity)
    if command -v singularity >/dev/null; then echo "  [ok]  singularity: $(singularity --version 2>&1 | head -1)"
    else echo "  [NO]  falta singularity (o apptainer). Cambia LANZADOR."; fallo=1; fi
    if [ -s "$IMAGEN" ]; then echo "  [ok]  imagen: $IMAGEN"
    else echo "  [NO]  no encuentro la imagen: $IMAGEN"
         echo "        singularity pull topcons2.img docker://nanjiang/topcons2"; fallo=1; fi ;;
  docker)
    if command -v docker >/dev/null; then echo "  [ok]  docker"
    else echo "  [NO]  falta docker. Cambia LANZADOR."; fallo=1; fi
    if docker ps --format '{{.Names}}' 2>/dev/null | grep -qx "$CONTENEDOR"; then
        echo "  [ok]  contenedor '$CONTENEDOR' levantado"
    else echo "  [NO]  el contenedor '$CONTENEDOR' no esta corriendo"
         echo "        docker ps  para ver cuales hay"; fallo=1; fi
    # Entrada y salida TIENEN que colgar del montaje, o el contenedor no las ve
    for ruta in "$INPUT" "$OUTDIR"; do
        caso=$(cd "$(dirname "$ruta")" 2>/dev/null && pwd)/$(basename "$ruta")
        case "$caso" in
          "$MONTAJE_HOST"/*) ;;
          *) echo "  [NO]  '$ruta' no cuelga de MONTAJE_HOST ($MONTAJE_HOST)"
             echo "        el contenedor solo ve lo que este montado ahi"
             fallo=1 ;;
        esac
    done
    [ "$fallo" -eq 0 ] && echo "  [ok]  rutas dentro del montaje ($MONTAJE_HOST -> $MONTAJE_CONTENEDOR)" ;;
  *)
    echo "  [NO]  LANZADOR='$LANZADOR' no valido (native, singularity o docker)"; fallo=1 ;;
esac

if [ -d "$BASE_DATOS" ]; then echo "  [ok]  base de datos: $BASE_DATOS ($(du -sh "$BASE_DATOS" 2>/dev/null | cut -f1))"
else echo "  [NO]  no encuentro la base de datos: $BASE_DATOS"; fallo=1; fi

for prog in parallel python3; do
    if command -v $prog >/dev/null; then echo "  [ok]  $prog"
    else echo "  [NO]  falta $prog"; fallo=1; fi
done
[ -x /usr/bin/time ] && echo "  [ok]  /usr/bin/time" || { echo "  [NO]  falta /usr/bin/time"; fallo=1; }
[ -x "$SELF" ] && echo "  [ok]  permiso de ejecucion" || { echo "  [NO]  falta: chmod +x $SELF"; fallo=1; }
if [ "$fallo" -ne 0 ]; then
    echo
    echo "  Corrige lo marcado [NO] y vuelve a lanzarlo."
    echo "  Si es la primera vez, los pasos de instalacion estan en la guia:"
    echo "    $(basename "$SELF") -g"
    exit 1
fi
if [ "$SOLO_COMPROBAR" -eq 1 ]; then
    echo
    echo "  ==========================================================="
    echo "   TODO CORRECTO. La instalacion esta lista."
    echo "  ==========================================================="
    echo "   Siguiente paso: una corrida de prueba con pocas secuencias"
    echo "     $(basename "$SELF") -i $INPUT -o $OUTDIR -j 4"
    echo "   Al terminar, mira $OUTDIR/calibracion.tsv para ajustar -j."
    echo
    exit 0
fi

# =============================================================================
#  2. PLAN
# =============================================================================
CORES=$(nproc); RAM_MB=$(free -m | awk '/^Mem:/{print $7}')
[ "$NCHUNKS" = "auto" ] && NCHUNKS=$(( JOBS > 4 ? JOBS : 4 ))
NSEQ=$(grep -c '^>' "$INPUT"); RESIDUOS=$(awk '/^>/{next}{n+=length($0)}END{print n+0}' "$INPUT")

echo
echo "==============================================================="
echo "  PASO 2/5  -  Plan de la corrida"
echo "==============================================================="
echo "  Esta maquina        : $CORES cores, $(python3 -c "print(f'{$RAM_MB/1024:.1f}')") GB de RAM libre"
echo "  Entrada             : $NSEQ secuencias, $RESIDUOS residuos"
echo "  Lanzador            : $LANZADOR"
echo
echo "  Procesos a la vez   : $JOBS"
echo "  Pedazos             : $NCHUNKS"
echo "  RAM estimada        : ~$(python3 -c "print(f'{$JOBS*$RAM_POR_JOB:.0f}')") GB  ($JOBS x $RAM_POR_JOB GB SUPUESTOS)"
echo
echo "  NO HAY ESTIMACION DE TIEMPO: este pipeline no esta calibrado."
echo "  El coste de TOPCONS2 depende de la busqueda de homologia, no del"
echo "  tamano de las secuencias. Esta corrida medira RAM y tiempo reales"
echo "  y los dejara en $OUTDIR/calibracion.tsv"
echo "  Haz la primera prueba con una muestra pequena, no con el proteoma."

if [ -t 0 ] && [ "$SI_A_TODO" -eq 0 ]; then
    echo; read -r -p "  Empezar? [s/N] " resp
    case "$resp" in s|S|y|Y|si|SI|Si) ;; *) echo "  Cancelado."; exit 0 ;; esac
fi

mkdir -p "$OUTDIR"; CHUNKDIR="$OUTDIR/chunks"; CHUNKOUT="$OUTDIR/por_chunk"; mkdir -p "$CHUNKOUT"

# =============================================================================
#  3. PARTICION
# =============================================================================
echo
echo "==============================================================="
echo "  PASO 3/5  -  Partiendo la entrada en $NCHUNKS pedazos"
echo "==============================================================="
HUELLA="$OUTDIR/.input.md5"; MD5=$(md5sum "$INPUT" | awk '{print $1}')
if [ -d "$CHUNKDIR" ] && [ -f "$HUELLA" ] && [ "$(cat "$HUELLA")" = "$MD5" ]; then
    echo "  Reanudando: reuso los $(ls "$CHUNKDIR"/*.faa 2>/dev/null | wc -l) pedazos anteriores."
else
    [ -d "$CHUNKDIR" ] && { echo "  La entrada cambio: borro pedazos y resultados viejos."
                            rm -rf "$CHUNKDIR" "$CHUNKOUT"; mkdir -p "$CHUNKOUT"; }
    echo "  Reparto por residuos, que aqui es solo una APROXIMACION: el coste"
    echo "  de TOPCONS2 lo manda la busqueda de homologia. Si calibracion.tsv"
    echo "  sale muy desbalanceado, habra que repartir por numero de secuencias."
    echo
    python3 - "$INPUT" "$NCHUNKS" "$CHUNKDIR" <<'PY' || exit 1
import os, sys
entrada, n, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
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
w = max(2, len(str(n)))
print(f"  {'pedazo':<14}{'seqs':>7}{'residuos':>10}{'largo min-max':>16}")
cargas = []
for i, items in enumerate(bins, 1):
    name = f"c{i:0{w}d}.faa"
    with open(os.path.join(outdir, name), "w") as out:
        for h, s in items:
            out.write(f">{h}\n")
            for k in range(0, len(s), 60): out.write(s[k:k+60] + "\n")
    L = [len(s) for _, s in items]; cargas.append(sum(L))
    print(f"  {name:<14}{len(items):>7}{sum(L):>10}{f'{min(L)}-{max(L)}':>16}")
print(f"\n  {len(recs)} secuencias en {n} pedazos")
print(f"  desbalance de residuos: {100*(max(cargas)-min(cargas))/max(cargas):.1f}%")
PY
    echo "$MD5" > "$HUELLA"
fi

# =============================================================================
#  4. CORRIDA
# =============================================================================
echo
echo "==============================================================="
echo "  PASO 4/5  -  Corriendo TOPCONS2  ($JOBS a la vez)"
echo "==============================================================="
echo "  Cada pedazo informa su tiempo, su RAM y cuantas secuencias no"
echo "  terminaron. Que alguna falle es esperable en TOPCONS2."
echo "  Si se corta, relanza el MISMO comando: sigue donde quedo."
echo
interrumpida() {
    trap - INT TERM
    echo; echo "  Interrumpida. Junto los pedazos que alcanzaron a terminar."
    fusionar 2>/dev/null; guia > "$OUTDIR/COMO_LEER_LOS_RESULTADOS.txt" 2>/dev/null
    echo; echo "  Parciales en: $OUTDIR/final/   (relanza igual para continuar)"
    exit 130
}
trap interrumpida INT TERM
T0=$(date +%s)
find "$CHUNKDIR" -name '*.faa' | sort | \
  parallel -j "$JOBS" --joblog "$OUTDIR/joblog.tsv" --bar \
    "$SELF" --chunk {} "$CHUNKOUT" "$LANZADOR" "$TOPCONS_SH" \
    "$IMAGEN" "$CONTENEDOR" "$BASE_DATOS" "$SCRATCH" \
    "$MONTAJE_HOST" "$MONTAJE_CONTENEDOR"
T1=$(date +%s)
trap - INT TERM
TOTAL=$(find "$CHUNKDIR" -name '*.faa' | wc -l); LISTOS=$(find "$CHUNKOUT" -name .done | wc -l)
echo
echo "  pedazos completos: $LISTOS de $TOTAL   |   tardo $(( (T1-T0)/60 )) min $(( (T1-T0)%60 )) s"
[ "$LISTOS" -lt "$TOTAL" ] && echo "  FALLARON $((TOTAL-LISTOS)). Relanza el mismo comando para reintentarlos."

# =============================================================================
#  5. FUSION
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
echo "  Predicciones  : $OUTDIR/final/query.result.txt"
echo "  Con resultado : $OUTDIR/final/query.result.txt.fa"
echo "  Sin terminar  : $OUTDIR/final/query.result.txt.unfinished.fa"
echo "  Calibracion   : $OUTDIR/calibracion.tsv   <-- con esto se ajusta -j"
echo "  Guia          : $OUTDIR/COMO_LEER_LOS_RESULTADOS.txt"
echo
echo "  SIGUIENTE PASO"
echo "    Si esto era una prueba: mira calibracion.tsv. La columna ram_gb"
echo "    dice cuanta memoria pide cada proceso; con eso se sube -j con"
echo "    fundamento en vez de a ojo."
echo
echo "    Si quedaron secuencias sin terminar, se reintentan lanzando otra"
echo "    corrida con ese mismo archivo como entrada:"
echo "      $(basename "$SELF") -i $OUTDIR/final/query.result.txt.unfinished.fa -o reintento"
echo
