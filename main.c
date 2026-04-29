#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define MAX_LINE_LENGTH 256
#define MAX_ATOMS 10000  // max number of atoms
#define MAX_BINS 1000    // histogram bins
#define MAX_TYPE_LENGTH 10 // atomic type length
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
typedef struct {
    double x;
    double y;
    double z;
    char type[MAX_TYPE_LENGTH];
} Atom;

double distance(Atom a, Atom b, double lattice[3][3]) {
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    double dz = a.z - b.z;

    dx -= round(dx);
    dy -= round(dy);
    dz -= round(dz);

    double fx = dx;
    double fy = dy;
    double fz = dz;

    dx = fx * lattice[0][0] + fy * lattice[1][0] + fz * lattice[2][0];
    dy = fx * lattice[0][1] + fy * lattice[1][1] + fz * lattice[2][1];
    dz = fx * lattice[0][2] + fy * lattice[1][2] + fz * lattice[2][2];

    return sqrt(dx * dx + dy * dy + dz * dz);
}

void read_xdatcar_info(const char *filename, double lattice[3][3], char ***atom_types, int **atom_counts, 
                       int *num_atom_types, int *total_atoms) {
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        perror("XDATCAR doesn't exist");
        exit(EXIT_FAILURE);
    }

    char line[MAX_LINE_LENGTH];

    //comment
    fgets(line, sizeof(line), file);

    //scale factor
    double scale_factor;
    fgets(line, sizeof(line), file);
    sscanf(line, "%lf", &scale_factor);
    
    //lattice
    for (int i = 0; i < 3; i++) {
        fgets(line, sizeof(line), file);
        sscanf(line, "%lf %lf %lf", &lattice[i][0], &lattice[i][1], &lattice[i][2]);
    }

    long temp_back = ftell(file);

    fgets(line, sizeof(line), file);
    line[strcspn(line, "\n")] = 0;
    *num_atom_types = 0;
    char *token = strtok(line, " \t\n");
    while (token != NULL) {
        (*num_atom_types)++;
        token = strtok(NULL, " \t\n");
    }

    printf("Number of atom types: %d\n", *num_atom_types);

    *atom_types = malloc(*num_atom_types * sizeof(char *));
    if (*atom_types == NULL) {
        perror("Malloc error for atom_types");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < *num_atom_types; i++) {
        (*atom_types)[i] = malloc(MAX_TYPE_LENGTH * sizeof(char));
        if ((*atom_types)[i] == NULL) {
            perror("Malloc error for atom_types");
            exit(EXIT_FAILURE);
        }
    }

    fseek(file, temp_back, SEEK_SET); // back to atomic types

    //atomic types
    fgets(line, sizeof(line), file);
    line[strcspn(line, "\n")] = '\0';
    token = strtok(line, " \t\n");
    int index = 0;
    while (token != NULL) {
        strcpy((*atom_types)[index], token);
        index++;
        token = strtok(NULL, " \t\n");
    }

    for (int i = 0; i < *num_atom_types; i++) {
        puts((*atom_types)[i]);
    }

    //atomic counts
    *atom_counts = malloc(*num_atom_types * sizeof(int));
    if (*atom_counts == NULL) {
        perror("Malloc error for atom counts");
        exit(EXIT_FAILURE);
    }

    fgets(line, sizeof(line), file);
    line[strcspn(line, "\n")] = '\0';
    token = strtok(line, " \t\n");
    *total_atoms = 0;
    index = 0;
    while (token != NULL) {
        (*atom_counts)[index] = atoi(token);
        *total_atoms += (*atom_counts)[index];
        index++;
        token = strtok(NULL, " \t\n");
    }

    fclose(file);
}

void convert_to_cartesian(double fractional[3], double lattice[3][3], double cartesian[3]) {
    cartesian[0] = fractional[0] * lattice[0][0] + fractional[1] * lattice[1][0] + fractional[2] * lattice[2][0];
    cartesian[1] = fractional[0] * lattice[0][1] + fractional[1] * lattice[1][1] + fractional[2] * lattice[2][1];
    cartesian[2] = fractional[0] * lattice[0][2] + fractional[1] * lattice[1][2] + fractional[2] * lattice[2][2];
}

void calculate_distance_supercell(Atom *positions, int atom_index1, int atom_index2, double lattice[3][3], int nx, int ny, int nz, double *distances, int *count) {
    double pos1_cart[3], pos2_cart[3], diff[3];

    double frac1[3] = {positions[atom_index1].x, positions[atom_index1].y, positions[atom_index1].z};
    convert_to_cartesian(frac1, lattice, pos1_cart);

    *count = 0;
    for (int i = -nx; i <= nx; i++) {
        for (int j = -ny; j <= ny; j++) {
            for (int k = -nz; k <= nz; k++) {
                double frac2[3] = {positions[atom_index2].x + i, positions[atom_index2].y + j, positions[atom_index2].z + k};
                convert_to_cartesian(frac2, lattice, pos2_cart);

                diff[0] = pos2_cart[0] - pos1_cart[0];
                diff[1] = pos2_cart[1] - pos1_cart[1];
                diff[2] = pos2_cart[2] - pos1_cart[2];

                distances[*count] = sqrt(diff[0] * diff[0] + diff[1] * diff[1] + diff[2] * diff[2]);
                (*count)++;
            }
        }
    }
}

void calculate_radial_distribution(const char *filename, const int is_volume_const, double lattice[3][3], char **atom_types, int *atom_counts, int num_atom_types, int total_atoms, int num_bins, double max_distance) {
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        perror("XDATCAR doesn't exist");
        exit(EXIT_FAILURE);
    }

    Atom *positions = malloc(total_atoms * sizeof(Atom));
    int ***histograms = malloc(num_atom_types * sizeof(int **));
    for (int i = 0; i < num_atom_types; i++) {
        histograms[i] = malloc(num_atom_types * sizeof(int *));
        for (int j = 0; j < num_atom_types; j++) {
            histograms[i][j] = calloc(num_bins, sizeof(int));
        }
    }

    double bin_size = max_distance / num_bins;
    char line[MAX_LINE_LENGTH];
    int current_step = 0;

    // Пропускаем заголовок файла XDATCAR
    for (int i = 0; i < 7; i++) {
        fgets(line, sizeof(line), file);
    }

    while ((fgets(line, sizeof(line), file) != NULL)) {
        if (strstr(line, "Direct") != NULL) {
            current_step++;
            continue;
        }

        for (int i = 0; i < total_atoms; i++) {
            sscanf(line, "%lf %lf %lf", &positions[i].x, &positions[i].y, &positions[i].z);
            if (i != total_atoms - 1) fgets(line, sizeof(line), file);

            int atom_counter = 0;
            for (int t = 0; t < num_atom_types; t++) {
                if (i < atom_counter + atom_counts[t]) {
                    strcpy(positions[i].type, atom_types[t]);
                    break;
                }
                atom_counter += atom_counts[t];
            }
        }

        for (int i = 0; i < total_atoms; i++) {
            for (int j = i + 1; j < total_atoms; j++) {
                double distances[27];
                int count;
                calculate_distance_supercell(positions, i, j, lattice, 1, 1, 1, distances, &count);

                for (int d = 0; d < count; d++) {
                    if (distances[d] < max_distance) {
                        int bin_index = (int)(distances[d] / bin_size);

                        if (distances[d] < 0.5) {
                            printf("current_step=%d, i=%d, j=%d, d=%d, distances[d]=%lf, pos1=(%lf, %lf, %lf), pos2=(%lf, %lf, %lf)\n",
           current_step, i, j, d, distances[d],
           positions[i].x, positions[i].y, positions[i].z,
           positions[j].x, positions[j].y, positions[j].z);
}

                        //if (distances[d] < 0.5) printf("%d, %d, %d, %d, %lf\n", current_step, i, j, d, distances[d]) ; //; exit(EXIT_FAILURE);}

                        int type_i = -1, type_j = -1;
                        for (int t = 0; t < num_atom_types; t++) {
                            if (strcmp(positions[i].type, atom_types[t]) == 0) type_i = t;
                            if (strcmp(positions[j].type, atom_types[t]) == 0) type_j = t;
                        }

                        histograms[type_i][type_j][bin_index]++;
                        histograms[type_j][type_i][bin_index]++;
                    }
                }
            }
        }
    
        if (is_volume_const == 0) {
            for (int i = 0; i < 7; i++) {
                fgets(line, sizeof(line), file);
                }
        }
    }

    double bx_cx = lattice[1][1] * lattice[2][2] - lattice[1][2] * lattice[2][1];
    double by_cy = lattice[1][2] * lattice[2][0] - lattice[1][0] * lattice[2][2];
    double bz_cz = lattice[1][0] * lattice[2][1] - lattice[1][1] * lattice[2][0];
    double cell_volume = fabs(lattice[0][0] * bx_cx + lattice[0][1] * by_cy + lattice[0][2] * bz_cz);

    double normalization_factor = (4.0 / 3.0) * M_PI * total_atoms;
    double PCFdat;

    for (int t1 = 0; t1 < num_atom_types; t1++) {
        for (int t2 = 0; t2 < num_atom_types; t2++) {
            char filename[50];
            snprintf(filename, sizeof(filename), "PCF_%s-%s.txt", atom_types[t1], atom_types[t2]);

            FILE *output_file = fopen(filename, "w");
                if (output_file == NULL) {
                    perror("Ошибка открытия файла для записи");
                    exit(EXIT_FAILURE);
                }
            fprintf(output_file, "#Pair correlation function for types %s-%s:\n", atom_types[t1], atom_types[t2]);
            for (int i = 0; i < num_bins; i++) {
                double r = (i + 0.5) * bin_size;
                double rho_id = (4.0 / 3.0) * M_PI * (pow((r + bin_size), 3) - pow(r, 3)) * total_atoms / cell_volume;
                //PCFdat = histograms[t1][t2][i] / (current_step * rho_id * total_atoms);
                PCFdat = histograms[t1][t2][i] * total_atoms / (current_step * atom_counts[t1] * atom_counts[t2] *rho_id);
                fprintf(output_file, "%lf %lf\n", r, PCFdat);
            }
            fclose(output_file);
        }
    }

    for (int i = 0; i < num_atom_types; i++) {
        for (int j = 0; j < num_atom_types; j++) {
            free(histograms[i][j]);
        }
        free(histograms[i]);
    }
    free(histograms);
    free(positions);
    fclose(file);
}

int main() {
    const char *filename = "XDATCAR_new";
    double lattice[3][3];
    char **atom_types;
    int *atom_counts;
    int num_atom_types;
    int total_atoms;
    const int is_volume_const = 0;

    printf("Reading XDATCAR...\n");
    read_xdatcar_info(filename, lattice, &atom_types, &atom_counts, &num_atom_types, &total_atoms);

    int num_bins = 1000;
    double max_distance = 10.0;

    calculate_radial_distribution(filename, is_volume_const, lattice, atom_types, atom_counts, num_atom_types, total_atoms, num_bins, max_distance);

    for (int i = 0; i < num_atom_types; i++) {
        free(atom_types[i]);
    }
    free(atom_types);
    free(atom_counts);

    return 0;
}