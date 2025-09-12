#!/bin/bash
year=2025
month=07

# Path to the directory containing the files
dir_path="/sps/grand/data/gp80/GrandRoot/$year/$month"
# dir_path="/sps/grand/jlavoisier/output/GP13_T3_offline/2025/07"

# Directory for the output .out files of the SLURM jobs
output_dir_out="/sps/grand/jlavoisier/output/data_treatment/$year/$month/out_Full_file_treatment"
mkdir -p "$output_dir_out"

# If the directory does not exist, exit the script
if [ ! -d "$dir_path" ]; then
    echo "Le répertoire $dir_path n'existe pas."
    exit 1
fi

# List all files in the 'month' directory
listeoffiles=$(ls "$dir_path")
# listeoffiles=$(ls "$dir_path" | grep -E 'RUN10129')

# Loop over each file in the list
for file in $listeoffiles
do
        # Printname of the file being processed
        echo "Traitement du fichier : $file"
        
        # Build the full path of the file
        full_path="$dir_path/$file"

        # Create a new SLURM script file
        echo "#!/bin/bash" > "treat_${file}.bash"
        echo "#SBATCH -t 0-10:00 -n 1 --mem 2G" >> "treat_${file}.bash"
        echo "#SBATCH -o $output_dir_out/%j_${file}.out" >> "treat_${file}.bash"
        # echo "#SBATCH -e $output_dir_err/%j_${file}.err" >> "treat_${file}.bash"
        echo "python /pbs/home/j/jlavoisier/proceeding_data/analysis_init/treatment_launchers/Full_file_treatment.py $full_path" >> "treat_${file}.bash"

        # Submit the script to SLURM
        sbatch "treat_${file}.bash"

        # Delete the script file after submission (optional)
        rm "treat_${file}.bash"

    # fi
done