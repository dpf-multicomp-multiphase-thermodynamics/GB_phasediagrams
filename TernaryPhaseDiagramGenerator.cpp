#include "./General.h"
#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdlib>
#include <unistd.h>
#include <map>

using namespace std;

struct Point {
    //double x;
    double y;
    double z;
};

double distance(const Point& p1, const Point& p2) {
    //double dx = p2.x - p1.x;
    double dy = p2.y - p1.y;
    double dz = p2.z - p1.z;
    return std::sqrt(dy * dy + dz * dz);
}

#define N 3

void calculateWeightMatrix(int Adjacency[], int WeightMatrix[]) {
    for (int i = 0; i < N; i++) {
        double sum = 0.0;
        for (int j = 0; j < N; j++) {
            sum += Adjacency[i * N + j];
        }
        WeightMatrix[i * N + i] = sum;
    }
}

void calculateLaplacian(int WeightMatrix[], int Adjacency[], double Laplacian[]) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            Laplacian[i * N + j] = WeightMatrix[i * N + j] - Adjacency[i * N + j];
        }
    }
}

void jacobi(int Adjacency[], double d[]) {

    int WeightMatrix[N * N] = {0};
    double Laplacian[N * N];
    double V[N * N];
    

    calculateWeightMatrix(Adjacency, WeightMatrix);
    calculateLaplacian(WeightMatrix, Adjacency, Laplacian);

    // Convert matrices inside the jacobi function to arrays
    double b[N];
    double z[N];
    double t;
    double c;
    double s;
    double tau;
    double theta;

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            V[i * N + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (int i = 0; i < N; i++) {
        d[i] = Laplacian[i * N + i];
        b[i] = d[i];
        z[i] = 0.0;
    }

    for (int i = 0; i < 100; i++) {
        double sm = 0.0;
        for (int p = 0; p < N - 1; p++) {
            for (int q = p + 1; q < N; q++) {
                sm += std::fabs(Laplacian[p * N + q]);
            }
        }

        if (sm < 1e-6) {
            return;
        }

        if (i < 4) {
            tau = 0.2 * sm / (N * N);
        } else {
            tau = 0.0;
        }

        for (int p = 0; p < N - 1; p++) {
            for (int q = p + 1; q < N; q++) {
                t = std::fabs(Laplacian[p * N + q]);

                if (i > 4 && (std::fabs(d[p]) + t) == std::fabs(d[p]) && (std::fabs(d[q]) + t) == std::fabs(d[q])) {
                    Laplacian[p * N + q] = 0.0;
                } else if (t > tau) {
                    theta = 0.5 * (d[q] - d[p]) / t;
                    if (theta >= 0.0) {
                        t = 1.0 / (theta + std::sqrt(1.0 + theta * theta));
                    } else {
                        t = -1.0 / (-theta + std::sqrt(1.0 + theta * theta));
                    }
                    c = 1.0 / std::sqrt(1.0 + t * t);
                    s = t * c;
                    tau = s / (1.0 + c);
                    d[p] -= t * t * b[p];
                    d[q] += t * t * b[q];
                    b[p] -= t * Laplacian[p * N + q];
                    b[q] += t * Laplacian[p * N + q];
                    Laplacian[p * N + q] = 0.0;

                    for (int j = 0; j < p; j++) {
                        Laplacian[j * N + p] = Laplacian[j * N + p] - s * (Laplacian[j * N + q] + Laplacian[j * N + p] * tau);
                        Laplacian[j * N + q] = Laplacian[j * N + q] + s * (Laplacian[j * N + p] - Laplacian[j * N + q] * tau);
                    }

                    for (int j = p + 1; j < q; j++) {
                        Laplacian[p * N + j] = Laplacian[p * N + j] - s * (Laplacian[j * N + q] + Laplacian[p * N + j] * tau);
                        Laplacian[j * N + q] = Laplacian[j * N + q] + s * (Laplacian[p * N + j] * tau);
                    }

                    for (int j = q + 1; j < N; j++) {
                        Laplacian[p * N + j] = Laplacian[p * N + j] - s * (Laplacian[q * N + j] + Laplacian[p * N + j] * tau);
                        Laplacian[q * N + j] = Laplacian[q * N + j] + s * (Laplacian[p * N + j] - Laplacian[q * N + j] * tau);
                    }

                    for (int j = 0; j < N; j++) {
                        V[j * N + p] = V[j * N + p] - s * (V[j * N + q] + V[j * N + p] * tau);
                        V[j * N + q] = V[j * N + q] + s * (V[j * N + p] - V[j * N + q] * tau);
                    }
                }
            }
        }
    }
}

int eigenzeros(int Adjacency[]) {
    double eigenvalues[N];
    jacobi(Adjacency, eigenvalues);

    int zeroCount = 0;
    for (int i = 0; i < N; i++) {
        if (std::round(eigenvalues[i]) == 0) {
            zeroCount++;
        }
    }

    return zeroCount;
}

int main(int argc, char* argv[])
{
//******************************************** Constants
	double Pi = 3.1415;
	double R  = 8.315;

//******************************************** Folders
// Input parameters
	string filename = "TCFE10_MOBFE5_FeNiCr_FCC_A1_723K_N1000.dat";
    ifstream file(filename);
    int count = 0;
    char c;
    while (file.get(c)) {
        if (c == '\n') {
            count++;
        }
    }
    file.close();
	int NUM_ROWS = count-1;


    // Find the positions of the underscores
    size_t underscore1_pos = filename.find('_');
    size_t underscore2_pos = filename.find('_', underscore1_pos + 1);

    if (underscore1_pos != std::string::npos && underscore2_pos != std::string::npos) {
        // Extract the substrings between the underscores
        std::string extracted_name1 = filename.substr(underscore2_pos + 1, 2);
        std::string extracted_name2 = filename.substr(underscore2_pos + 3, 2);
        std::string extracted_name3 = filename.substr(underscore2_pos + 5, 2);

        // Open the output file
		ofstream out_file09("elements.dat", ios::out);

        if (out_file09.is_open()) {
            out_file09 << extracted_name1 << "\n" << extracted_name2 << "\n" << extracted_name3;
            out_file09.close();
        } 
    }


	Array3D tcdata(1, 21, 501510); // TC DATA: (1)Free energy [J/mol]	(2)Chemical Potential of x1 [J/mol] (3)Chemical potential of x2 [J/mol] 
				     //          (4)Enthalpy of mixing BCC_A2 [J/mol]	(5)Derivative of mixing enthalpy of x1 [J/mol]	(6)Derivative of mixing enthalpy of x2 [J/mol]
				     //          (7)Mobility of base element	(8)Mobility of x1	(9)Mobility of x2	(10)Composition of x1
					 //			 (11)Composition of x2		(12)Stability Coefficient
	std::ifstream inFile("TCFE10_MOBFE5_FeNiCr_FCC_A1_723K_N1000.dat");
  	std::string header;
	std::getline(inFile, header);
	std::string line;
	for(int j = 0; j < NUM_ROWS; j++)
	
        {
		inFile >> tcdata(0, 0, j);
		inFile >> tcdata(0, 1, j);
		inFile >> tcdata(0, 2, j);
		inFile >> tcdata(0, 3, j);
		inFile >> tcdata(0, 4, j);
		inFile >> tcdata(0, 5, j);
		inFile >> tcdata(0, 6, j);
		inFile >> tcdata(0, 7, j);
		inFile >> tcdata(0, 8, j);
		inFile >> tcdata(0, 9, j);
		inFile >> tcdata(0, 10, j);
		inFile >> tcdata(0, 11, j);
	}
	inFile.close();


  map<double, int> freq;
  for (int i = 0; i < NUM_ROWS; i++) {
    freq[tcdata(0, 9, i)]++;
  }


  vector<double> elements;
  for (auto it = freq.begin(); it != freq.end(); it++) {
    elements.push_back(it->first);
  }
  sort(elements.begin(), elements.end());

  int loops = 0;
  for (int i = 0; i < elements.size(); i++) {
		loops=loops+1;
  }

Array3D spindata(1, 13, 501510);
Array3D spinoid(1, 5, 501510);

//////////////////////////////// Input parameters /////////////////////////////////////// 

double rho1 = 0.9; // density value to perform the study
    double step_size = 0.001; // data resolution (compositional resolution)
    int resol_comp = 1/step_size;
    int filter_val = 5; //parameter to filter data- if needed
double deltafactor = 21*step_size; // threshold value for adjacency matrix calculation (for phase numbers)
	double factor= 1; //for BCC and 0.20582 for FCC
	double E_PotFe = -39655.3;
	double G0_Fe = tcdata(0,0,0);
	double G0_X1 = tcdata(0,0,NUM_ROWS-1);
	double G0_X2 = tcdata(0,0,resol_comp);
	double E_PotX1 = -41199.1;
	double E_PotX2 = -38015.1;


////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////// Calculation for effect of density ///////////////////////////////////
	for(int j = 0; j < NUM_ROWS; j++){
		tcdata(0,12, j) = (E_PotX1 + (G0_X1-E_PotX1)) - (E_PotFe + (G0_Fe-E_PotFe)) + tcdata(0, 4, j) - tcdata(0, 1, j); // Entropy term Mn
		tcdata(0,13, j) = (E_PotX2 + (G0_X2-E_PotX2)) - (E_PotFe + (G0_Fe-E_PotFe)) + tcdata(0, 5, j) - tcdata(0, 2, j); // Entropy term Cr
		tcdata(0,14,j) = (rho1*rho1*E_PotX1 + rho1*(G0_X1-E_PotX1)) - (rho1*rho1*E_PotFe + rho1*(G0_Fe-E_PotFe)) + rho1*rho1*tcdata(0, 4, j) - tcdata(0, 12, j); // Chemical potential for Mn @ rho1
		tcdata(0,15,j)  = (rho1*rho1*E_PotX2 + rho1*(G0_X2-E_PotX2)) - (rho1*rho1*E_PotFe + rho1*(G0_Fe-E_PotFe)) + rho1*rho1*tcdata(0, 5, j) - tcdata(0, 13, j); // Chemical potential for Cr @ rho1

		tcdata(0,18,j)  = (1.-tcdata(0, 9, j)-tcdata(0, 10, j))*(E_PotFe + (G0_Fe-E_PotFe)) + tcdata(0, 9, j)*(E_PotX1 + (G0_X1-E_PotX1)) + tcdata(0, 10, j)*(E_PotX2 + (G0_X2-E_PotX2)) + tcdata(0, 3, j) - tcdata(0, 0, j); // Entropy term for Gibbs free energy
		tcdata(0,19,j)  = (1.-tcdata(0, 9, j)-tcdata(0, 10, j))*(rho1*rho1*E_PotFe + rho1*(G0_Fe-E_PotFe)) + tcdata(0, 9, j)*(rho1*rho1*E_PotX1 + rho1*(G0_X1-E_PotX1)) + tcdata(0, 10, j)*(rho1*rho1*E_PotX2 + rho1*(G0_X2-E_PotX2)) + rho1*rho1*tcdata(0, 3, j) - tcdata(0, 18, j); // Gibbs free energy for rho1
	}

int startindex[loops];
int index2 = 0;
for (int j = 1; j < loops-1; j++){

	startindex[j] = 0;
	for (int i = 0; i<j; i++){
	startindex[j] = startindex[j] + freq[elements[i]];
	} 


	int sizeX = freq[elements[j]]; 

	for(int i = 1; i < sizeX-1; i++){

				int index = startindex[j] + i;

				spindata(0,1,index) = (tcdata(0, 2, index)-tcdata(0, 2, index-1))/step_size;
				spindata(0,2,index) = (tcdata(0, 1, index)-tcdata(0, 1, index-freq[elements[j-1]]))/step_size;
				spindata(0,3,index) = (tcdata(0, 2, index)-tcdata(0, 2, index-freq[elements[j-1]]))/step_size;
				spindata(0,4,index) = (spindata(0,1,index)*spindata(0,2,index))-(spindata(0,3,index)*spindata(0,3,index));				

				/////////////////////////////////// Change in density study /////////////////////////////////////////
				/////////////////////////////////// rho 1 ///////////////////////////////////////////////////////////

				spindata(0,5,index) = (tcdata(0, 15, index)-tcdata(0, 15, index-1))/step_size;
				spindata(0,6,index) = (tcdata(0, 14, index)-tcdata(0, 14, index-freq[elements[j-1]]))/step_size;
				spindata(0,7,index) = (tcdata(0, 15, index)-tcdata(0, 15, index-freq[elements[j-1]]))/step_size;
				spindata(0,8,index) = (spindata(0,5,index)*spindata(0,6,index))-(spindata(0,7,index)*spindata(0,7,index));	

				/////////////////////////////////// Change in density study /////////////////////////////////////////
				/////////////////////////////////// rho 2 ///////////////////////////////////////////////////////////

				spindata(0,9,index) = (tcdata(0, 17, index)-tcdata(0, 17, index-1))/step_size;
				spindata(0,10,index) = (tcdata(0, 16, index)-tcdata(0, 16, index-freq[elements[j-1]]))/step_size;
				spindata(0,11,index) = (tcdata(0, 17, index)-tcdata(0, 17, index-freq[elements[j-1]]))/step_size;
				spindata(0,12,index) = (spindata(0,9,index)*spindata(0,10,index))-(spindata(0,11,index)*spindata(0,11,index));	
		
			////////////////////////////////////Gibbs free energy change with density/////////////////////////////

			spinoid(0,0,index2) = tcdata(0, 9, index); // X1 concentration
			spinoid(0,1,index2) = tcdata(0, 10, index); // X2 concentration
			spinoid(0,2,index2) = tcdata(0, 0, index); // Gibbs free energy [J/mol] @ rho = 1
			spinoid(0,3,index2) = tcdata(0, 19, index); // Gibbs free energy [J/mol] @ rho = 0.9
			spinoid(0,4,index2) = tcdata(0, 20, index); // Gibbs free energy [J/mol] @ rho = 0.8
			index2++;

	    }
    }

ofstream out_file39("Filtered_TC_data.dat", ios::out);
out_file39 << 3 << std::endl;
out_file39 << NUM_ROWS << std::endl;
if (rho1 == 1.0) {
for (int i = 0; i < NUM_ROWS; i++){
	out_file39 << tcdata(0, 9, i) << "	" << tcdata(0, 10, i) <<"	"<< tcdata(0, 0, i) << endl;
}}
else{
for (int i = 0; i < NUM_ROWS; i++){
	out_file39 << tcdata(0, 9, i) << "	" << tcdata(0, 10, i) <<"	"<< tcdata(0, 19, i) << endl;
}}

system("qconvex<Filtered_TC_data.dat Fv Qt>facetsvertices.dat");

//////////////////////////////// Data Processing for miscibility region @ rho =1 ////////////////////////////////////

std::ifstream hy1File("Filtered_TC_data.dat");
if (!hy1File) {
    std::cerr << "Failed to open the file Filtered_TC_data" << std::endl;
    return 1;
}

// Read the number of lines in the file
int lineCount = 0;
std::string hyline;
while (std::getline(hy1File, hyline)) {
    lineCount++;
}

int numofPoints = lineCount-2;

Array3D hy1data(1, 3, numofPoints);

// Reset the file state and move the file pointer to the beginning
hy1File.clear();
hy1File.seekg(0);

// Skip the first two lines
std::getline(hy1File, hyline);
std::getline(hy1File, hyline);

// Read the remaining lines and store the data in two columns
std::vector<double> column1(numofPoints);
std::vector<double> column2(numofPoints);
int index = 0;
while (std::getline(hy1File, hyline)) {
    std::istringstream iss(hyline);
    double value1;
    double value2;
    if (iss >> value1 >> value2) {
        hy1data(0,0,index) = value1;
        hy1data(0,1,index) = value2;
        index++;
    }
}
hy1File.close();

std::ifstream facet1File("facetsvertices.dat");
if (!facet1File) {
    std::cerr << "Failed to open the file facetsvertices" << std::endl;
    return 1;
}

// Read the number from the first line
int numofFacets;
facet1File >> numofFacets;
int numofData = 0;

// Skip the first line
std::getline(facet1File, line);

while (std::getline(facet1File, line)) {
    std::istringstream iss(line);
    double value1;
    if (iss >> value1) {
        numofData = numofData + value1;
    }
}
numofData = numofData + numofFacets;
// Reset the file state and move the file pointer to the beginning
facet1File.clear();
facet1File.seekg(0);

// Skip the first line
std::getline(facet1File, line);

// Read the rest of the lines and store them in an array
std::vector<std::string> lines;
std::string fcdata;
while (std::getline(facet1File, fcdata)) {
    lines.push_back(fcdata);
}

// Reset the file state and move the file pointer to the beginning
facet1File.clear();
facet1File.seekg(0);

// Skip the first line
std::getline(facet1File, line);



Array3D celltype(1, 1, numofFacets);


// Read the remaining lines and store the data in two columns
std::vector<double> fccolumn(numofFacets);
int highfacetpoints = 0;    
int fcindex = 0;
while (std::getline(facet1File, line)) {
    std::istringstream iss(line);
    int value1;
    if (iss >> value1) {
		if (value1 > highfacetpoints){
			highfacetpoints = value1;
		}
		if (value1 == 3){
        celltype(0,0,fcindex) = 5.;
		}
		if (value1 > 3){
        celltype(0,0,fcindex) = 7.;
		}
        fcindex++;
    }
}

// Reset the file state and move the file pointer to the beginning
facet1File.clear();
facet1File.seekg(0);
std::getline(facet1File, line);
Array3D phasenumber(1, 1, numofFacets);
int phnumcount = 0;
std::string fcline;
std::vector<std::vector<std::string>> facetdata;

int Adjacency[N*N];

while (std::getline(facet1File, fcline)) {
    std::istringstream iss(fcline);
    int numColumns;
    iss >> numColumns;

    std::vector<int> dataArray(numColumns);


    for (int i = 0; i < numColumns; ++i) {
        iss >> dataArray[i];
    }

    std::vector<Point> points;
    for (int i = 0; i < numColumns; ++i) {
        Point p;
        p.y = hy1data(0,0,dataArray[i]);
        p.z = hy1data(0,1,dataArray[i]);
        points.push_back(p);
    }

    std::vector<double> dist(numColumns*numColumns);
    int adjcount = 0;
    for (int i = 0; i < numColumns; ++i) {
        for (int j = 0; j < numColumns; ++j) {
            dist[adjcount] = distance(points[i], points[j]);
			if ((dist[adjcount] < deltafactor)){
            Adjacency[adjcount] = 1;
			}
            if ((dist[adjcount] >= deltafactor)){
            Adjacency[adjcount] = 0;
            }
		adjcount++;
        }
	}
    phasenumber(0,0,phnumcount) = eigenzeros(Adjacency);
	phnumcount = phnumcount + 1;
}
facet1File.close();



/////////////////////////////////////////////// Print out @ rho = 1///////////////////////////////////////////

ofstream out_file69("paraview_output.vtk", ios::out);
out_file69 <<"# vtk DataFile Version 3.0"<< std::endl;
out_file69 <<"phase diagram"<< std::endl;
out_file69 <<"ASCII"<< std::endl;
out_file69 <<"DATASET UNSTRUCTURED_GRID"<< std::endl;
out_file69 <<"POINTS "<<numofPoints<<" float"<< std::endl;
for (int i = 0; i < numofPoints; ++i) {
    out_file69 << hy1data(0,2,i) <<"	"<< hy1data(0,0,i) <<"	"<< hy1data(0,1,i) << std::endl;
}

out_file69 << "CELLS "<< numofFacets <<" "<< numofData<< std::endl;
for (const auto& fcdata : lines) {
    out_file69 << fcdata << std::endl;
}

out_file69 <<"CELL_TYPES "<<numofFacets<< std::endl;
for (int i = 0; i < numofFacets; ++i) {
    out_file69 << celltype(0,0,i) << std::endl;
}


out_file69 <<"CELL_DATA "<<numofFacets<< std::endl;
out_file69 <<"SCALARS scalars int"<< std::endl;
out_file69 <<"LOOKUP_TABLE default"<< std::endl;
for (int i = 0; i < numofFacets; ++i) {
    out_file69 << phasenumber(0,0,i) << std::endl;
}


ofstream out_file109("PhaseInformation.dat", ios::out);
out_file109 << "CELLS "<< numofFacets <<" "<< numofData<< std::endl;
int printint = 0;
for (const auto& fcdata : lines) {
    out_file109 << fcdata <<"	"<< phasenumber(0,0,printint) << std::endl;
	printint++;
}
////////////////////////////////////// end rho = 1 ////////////////////////////////////////
system("python PhaseDiagramGenerator.py");
return 0;
}