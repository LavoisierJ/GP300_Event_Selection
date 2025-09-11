#!/bin/bash
year=2025
month=07
# Chemin vers le répertoire contenant les fichiers
dir_path="/sps/grand/data/gp80/GrandRoot/$year/$month"
# dir_path="/sps/grand/jlavoisier/output/GP13_T3_offline/2025/07"

# Répertoire pour les fichiers out de sortie des jobs SLURM
output_dir_out="/sps/grand/jlavoisier/output/data_treatment/$year/$month/out_Full_file_treatment"
mkdir -p "$output_dir_out"

# Vérifie si le répertoire existe
if [ ! -d "$dir_path" ]; then
    echo "Le répertoire $dir_path n'existe pas."
    exit 1
fi

# Liste tous les fichiers dans le répertoire 'month'
listeoffiles=$(ls "$dir_path")
# listeoffiles=$(ls "$dir_path" | grep -E 'RUN10129')

# Boucle sur chaque fichier dans la liste
for file in $listeoffiles
do
    # # Extraire la date du nom du fichier (format: année+mois+jour)
    # date_str=$(echo "$file" | grep -oE '[0-9]{8}')

    # # Vérifier si la date est dans le format attendu
    # if [[ "$date_str" =~ ^[0-9]{8}$ ]]; then
    #     # Convertir la date en format comparable (AAAAMMJJ)
    #     file_date=$(date -d "${date_str:0:4}-${date_str:4:2}-${date_str:6:2}" +%Y%m%d)

        # Imprimer le nom du fichier en cours de traitement
        echo "Traitement du fichier : $file"
        
        # Construire le chemin complet du fichier
        full_path="$dir_path/$file"

        # Crée un nouveau fichier de script SLURM
        echo "#!/bin/bash" > "treat_${file}.bash"
        echo "#SBATCH -t 0-10:00 -n 1 --mem 2G" >> "treat_${file}.bash"
        echo "#SBATCH -o $output_dir_out/%j_${file}.out" >> "treat_${file}.bash"
        # echo "#SBATCH -e $output_dir_err/%j_${file}.err" >> "treat_${file}.bash"
        echo "python /pbs/home/j/jlavoisier/proceeding_data/analysis_init/treatment_launchers/Full_file_treatment.py $full_path" >> "treat_${file}.bash"

        # Soumet le script à SLURM
        sbatch "treat_${file}.bash"

        # Supprime le fichier de script après soumission (optionnel)
        rm "treat_${file}.bash"

    # fi
done