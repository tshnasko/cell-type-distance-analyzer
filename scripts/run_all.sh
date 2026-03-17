INPUT_DIR=$1
CONFIG=$2
MODE=$3

if [ -z "$INPUT_DIR" ] || [ -z "$CONFIG" ] || [ -z "$MODE" ]; then
    echo "Usage: bash run_all.sh <input_dir> <config_file> <IMMUNO|RNA>"
    exit 1
fi

OUT_CSV="qc_summary.csv"
HEADER_WRITTEN=0

for f in "$INPUT_DIR"/*.svg; do
    base=$(basename "$f")
    base="${base%_layers.svg}"
    base="${base%.svg}"

    case_id=""

    if [ "$MODE" = "IMMUNO" ]; then
        case_id="$base"
    elif [ "$MODE" = "RNA" ]; then
        if [[ "$base" =~ ^(.*(ALDH1A1|CALB1|ANXA1).*)$ ]]; then
            case_id="${BASH_REMATCH[1]}"
        else
            continue
        fi
    else
        echo "Invalid mode: $MODE"
        echo "Mode must be either IMMUNO or RNA"
        exit 1
    fi

    echo "Processing $case_id..."

    python src/snc_analysis/main.py --svg "$f" --case-id "$case_id" --config "$CONFIG"

    QC_FILE="outputs/data/processed_v3_1/immuno_analysis/${case_id}/qc_flags.csv"

    if [ -f "$QC_FILE" ]; then
        if [ $HEADER_WRITTEN -eq 0 ]; then
            head -n 1 "$QC_FILE" > "$OUT_CSV"
            HEADER_WRITTEN=1
        fi
        tail -n 1 "$QC_FILE" >> "$OUT_CSV"
    else
        echo "WARNING: QC file missing for $case_id"
    fi
done

echo "Final QC summary written to $OUT_CSV"