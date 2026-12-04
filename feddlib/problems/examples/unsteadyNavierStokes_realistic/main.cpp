#include <Tpetra_Core.hpp>

#include <Teuchos_GlobalMPISession.hpp>
#include <Teuchos_StackedTimer.hpp>
#include <Teuchos_CommHelpers.hpp>
#include <cmath>
#include <fstream>
#include <sstream>

#include "feddlib/core/FEDDCore.hpp"
#include "feddlib/core/FE/Domain.hpp"
#include "feddlib/core/FE/Helper.hpp"
#include "feddlib/core/Mesh/MeshPartitioner.hpp"
#include "feddlib/core/General/ExporterParaView.hpp"
#include "feddlib/core/General/HDF5Export.hpp"
#include "feddlib/core/General/HDF5Import.hpp"
#include "feddlib/core/LinearAlgebra/MultiVector.hpp"
#include "feddlib/core/General/BCBuilder.hpp"
#include "feddlib/problems/Solver/DAESolverInTime.hpp"
#include "feddlib/problems/Solver/NonLinearSolver.hpp"
#include "feddlib/problems/specific/Laplace.hpp"
#include "feddlib/problems/specific/NavierStokes.hpp"

/*!
 main of time-dependent Navier-Stokes problem on realistic geometries

 Same structure as the unsteadyNavierStokes example, but
 - only unstructured meshes,
 - density, viscosity, boundary flags, inflow rates and outlet resistances
   are read from a metadata file (simulation_metadata.txt, see README.md),
 - inlets: flow-rate boundary condition with a Laplace inflow profile,
 - outlets: resistance boundary condition P = P_distal + R * Q for each outlet.

 @brief time-dependent Navier-Stokes main for realistic geometries
 */

using namespace std;
using namespace Teuchos;
using namespace FEDD;

typedef unsigned UN;
typedef default_sc SC;
typedef default_lo LO;
typedef default_go GO;
typedef default_no NO;

typedef Domain<SC,LO,GO,NO> Domain_Type;
typedef Teuchos::RCP<const Domain_Type> DomainConstPtr_Type;
typedef MultiVector<SC,LO,GO,NO> MultiVector_Type;
typedef Teuchos::RCP<MultiVector_Type> MultiVectorPtr_Type;
typedef Teuchos::RCP<const MultiVector_Type> MultiVectorConstPtr_Type;

// ############################################################################
// Boundary condition functions
// ############################################################################

void zeroDirichlet(double* x, double* res, double t, const double* parameters){
    res[0] = 0.;
    return;
}

void zeroDirichlet2D(double* x, double* res, double t, const double* parameters){
    res[0] = 0.;
    res[1] = 0.;
    return;
}

void zeroDirichlet3D(double* x, double* res, double t, const double* parameters){
    res[0] = 0.;
    res[1] = 0.;
    res[2] = 0.;
    return;
}

// Source term of the inflow profile problem -Laplace(s) = 1
void oneFunc(double* x, double* res, double* parameters){
    res[0] = 1.;
    return;
}

/*!
 Flow rate Q(t) of an inlet: constant value or periodic (t,Q) table, times a ramp.
 parameters[4]: ramp time (0: no ramp)
 parameters[5]: number of table rows n (0: constant flow rate)
 parameters[6]: constant flow rate (n=0) or period of the table (n>0)
 parameters[7 ... 7+n-1]: times, parameters[7+n ... 7+2n-1]: flow rates
 */
double flowRate(double t, const double* parameters){

    double Q = parameters[6];
    int n = (int) parameters[5];
    if (n > 0) {
        const double* times = parameters + 7;
        const double* rates = parameters + 7 + n;
        double period = parameters[6];
        double tau = t - times[0];
        tau = times[0] + tau - period * std::floor(tau / period); // tau in [t_0, t_0 + period)
        if (tau >= times[n-1]) { // between the last row and the first row of the next period
            double gap = times[0] + period - times[n-1];
            double w = gap > 0. ? (tau - times[n-1]) / gap : 0.;
            Q = (1.-w) * rates[n-1] + w * rates[0];
        }
        else {
            int i = 1;
            while (times[i] <= tau)
                i++;
            double w = (tau - times[i-1]) / (times[i] - times[i-1]);
            Q = (1.-w) * rates[i-1] + w * rates[i];
        }
    }

    double rampTime = parameters[4];
    if (rampTime > 0. && t < rampTime)
        Q *= t <= 0. ? 0. : 0.5 * ( 1. - cos( M_PI * t / rampTime ) );

    return Q;
}

/*!
 Flow-rate inflow. We use the external-vector BC of the BCBuilder: x[0] is the value of
 the Laplace inflow profile s in the current point (point coordinates are not needed).
 u = Q(t) / F * s * d
 parameters[0]: 1/F, with F the flux of s*d through the inlet
 parameters[1-3]: inflow direction d (inward mean normal of the inlet)
 parameters[4 ...]: flow rate, see flowRate()
 */
void flowRateInflow2D(double* x, double* res, double t, const double* parameters){

    double amplitude = flowRate(t, parameters) * parameters[0] * x[0];
    res[0] = amplitude * parameters[1];
    res[1] = amplitude * parameters[2];

    return;
}

void flowRateInflow3D(double* x, double* res, double t, const double* parameters){

    double amplitude = flowRate(t, parameters) * parameters[0] * x[0];
    res[0] = amplitude * parameters[1];
    res[1] = amplitude * parameters[2];
    res[2] = amplitude * parameters[3];

    return;
}

// ############################################################################
// Metadata file
// ############################################################################

struct Inlet {
    int flag;
    double flowRate = 0.;           // constant flow rate (used if there is no table)
    vec_dbl_Type times, rates;      // (t, Q) table, Q > 0 into the domain
    double period = 0.;
    double ramp = 0.;               // set from the problem xml
};

struct Outlet {
    std::string name;
    int flag;
    double Rp = 0., C = 0., Rd = 0.;
    double resistance = 0.;         // Rp + Rd
    double distalPressure = 0.;
};

struct Metadata {
    double density = -1.;
    double viscosity = -1.;         // kinematic viscosity
    vec_int_Type wallFlags;
    std::vector<Inlet> inlets;
    std::vector<Outlet> outlets;
};

/// Integer following "FEDDLib flag" in a line, -1 if there is none
int readFlag(const std::string& line){
    std::string::size_type pos = line.find("FEDDLib flag");
    if (pos == std::string::npos)
        return -1;
    std::istringstream stream(line.substr(pos + 12));
    int flag = -1;
    stream >> flag;
    return flag;
}

/*!
 Reads the simulation metadata file (simulation_metadata.txt). Used entries:
   Density: <rho>
   Viscosity (dynamic): <mu>                  (FEDDLib uses nu = mu / rho)
   Wall: ... FEDDLib flag <flag> ...
   RCR table: Outlet  Flag  Rp  C  Rd  Distal pressure   (one row per outlet)
   Boundary: inflow; FEDDLib flag <flag>
   Period: <T>
   BEGIN_INFLOW_WAVEFORM / END_INFLOW_WAVEFORM: rows "t Q"
 The outlets get the resistance R = Rp + Rd (steady limit of the RCR model; C is not used).
 The waveform uses the outward-normal convention (negative Q is inward), so it is
 negated here: in this example Q > 0 flows into the domain.
 */
Metadata readMetadata(std::string fileName){

    Metadata data;
    Inlet inlet;
    inlet.flag = -1;
    double dynamicViscosity = -1.;
    double sign = 1.;

    std::ifstream file(fileName.c_str());
    TEUCHOS_TEST_FOR_EXCEPTION(!file, std::runtime_error, "Cannot open metadata file " << fileName);
    std::string line;
    bool rcrTable = false, waveform = false;
    while (std::getline(file, line)) {
        std::istringstream stream(line);
        std::string first;
        stream >> first;

        if (waveform) {
            if (first == "END_INFLOW_WAVEFORM") {
                waveform = false;
                continue;
            }
            double t, Q;
            std::istringstream values(line);
            if (values >> t >> Q) {
                inlet.times.push_back(t);
                inlet.rates.push_back(Q);
            }
        }
        else if (rcrTable) {
            Outlet outlet;
            std::istringstream values(line);
            if (values >> outlet.name >> outlet.flag >> outlet.Rp >> outlet.C >> outlet.Rd >> outlet.distalPressure) {
                outlet.resistance = outlet.Rp + outlet.Rd;
                data.outlets.push_back(outlet);
            }
            else if (!data.outlets.empty())
                rcrTable = false; // end of the table
        }
        else if (line.compare(0, 8, "Density:") == 0)
            std::istringstream(line.substr(8)) >> data.density;
        else if (line.compare(0, 20, "Viscosity (dynamic):") == 0)
            std::istringstream(line.substr(20)) >> dynamicViscosity;
        else if (line.compare(0, 22, "Viscosity (kinematic):") == 0)
            std::istringstream(line.substr(22)) >> data.viscosity;
        else if (line.compare(0, 5, "Wall:") == 0 && readFlag(line) >= 0)
            data.wallFlags.push_back(readFlag(line));
        else if (first == "Outlet" && line.find("Flag") != std::string::npos)
            rcrTable = true;
        else if (line.compare(0, 9, "Boundary:") == 0 && readFlag(line) >= 0)
            inlet.flag = readFlag(line);
        else if (line.compare(0, 7, "Period:") == 0)
            std::istringstream(line.substr(7)) >> inlet.period;
        else if (line.find("negative Q is inward") != std::string::npos)
            sign = -1.;
        else if (first == "BEGIN_INFLOW_WAVEFORM")
            waveform = true;
    }

    for (int i=0; i<inlet.rates.size(); i++)
        inlet.rates[i] *= sign;
    if (inlet.period <= 0. && inlet.times.size() > 1)
        inlet.period = inlet.times.back() - inlet.times.front();
    data.inlets.push_back(inlet);

    // FEDDLib's Navier-Stokes uses the kinematic viscosity nu = mu / rho
    if (dynamicViscosity > 0.)
        data.viscosity = dynamicViscosity / data.density;

    TEUCHOS_TEST_FOR_EXCEPTION(data.density <= 0. || data.viscosity <= 0., std::runtime_error, "Metadata needs Density and Viscosity.");
    TEUCHOS_TEST_FOR_EXCEPTION(data.wallFlags.empty(), std::runtime_error, "Metadata needs the wall flag (Wall: ... FEDDLib flag <flag>).");
    TEUCHOS_TEST_FOR_EXCEPTION(inlet.flag < 0, std::runtime_error, "Metadata needs the inflow flag (Boundary: inflow; FEDDLib flag <flag>).");
    TEUCHOS_TEST_FOR_EXCEPTION(inlet.times.size() < 2, std::runtime_error, "Metadata needs the inflow waveform (BEGIN_INFLOW_WAVEFORM ... END_INFLOW_WAVEFORM).");
    for (int i=1; i<inlet.times.size(); i++)
        TEUCHOS_TEST_FOR_EXCEPTION(inlet.times[i] <= inlet.times[i-1], std::runtime_error, "Inflow waveform times must increase.");
    TEUCHOS_TEST_FOR_EXCEPTION(inlet.period < inlet.times.back() - inlet.times.front(), std::runtime_error, "Inflow period is shorter than the waveform.");
    TEUCHOS_TEST_FOR_EXCEPTION(data.outlets.empty(), std::runtime_error, "Metadata needs the RCR outlet table.");
    return data;
}

// ############################################################################
// Boundary integrals
// ############################################################################

struct BoundaryFace {
    vec_int_Type nodes;     // local (repeated) node ids
    vec_dbl_Type normal;    // outward unit normal
    double scaling;         // surface transformation scaling
};

/*!
 All local boundary faces with the given flag. The normal points out of the parent
 element, independently of the node ordering of the face.
 */
std::vector<BoundaryFace> getBoundaryFaces(DomainConstPtr_Type domain, int flag){

    int dim = domain->getDimension();
    vec2D_dbl_ptr_Type points = domain->getPointsRepeated();
    FiniteElement::ElementsPtr_Type elements = domain->getElementsC();

    std::vector<BoundaryFace> faces;
    SmallMatrix<SC> B(dim);
    vec_dbl_Type b(dim);
    for (UN T=0; T<elements->numberElements(); T++) {
        FiniteElement fe = elements->getElement( T );
        FiniteElement::ElementsPtr_Type subEl = fe.getSubElements(); // might be null
        for (int surface=0; surface<fe.numSubElements(); surface++) {
            FiniteElement feSub = subEl->getElement( surface );
            if (subEl->getDimension() != dim-1 || feSub.getFlag() != flag)
                continue;

            BoundaryFace face;
            face.nodes = feSub.getVectorNodeListNonConst();
            face.normal.resize(dim);
            double norm = 0.;
            Helper::computeSurfaceNormal(dim, points, face.nodes, face.normal, norm);

            // orientation: normal must point away from the center of the element
            double orientation = 0.;
            for (int d=0; d<dim; d++) {
                double center = 0.;
                for (int i=0; i<dim+1; i++)
                    center += points->at( fe.getNode(i) ).at(d) / (dim+1);
                orientation += face.normal[d] * ( points->at( face.nodes[0] ).at(d) - center );
            }
            for (int d=0; d<dim; d++)
                face.normal[d] *= (orientation < 0. ? -1. : 1.) / norm;

            Helper::buildTransformationSurface( face.nodes, points, B, b, domain->getFEType() );
            face.scaling = B.computeScaling();
            faces.push_back(face);
        }
    }
    return faces;
}

double sumAll(DomainConstPtr_Type domain, double value){
    double sum = 0.;
    reduceAll<int, double> (*domain->getComm(), REDUCE_SUM, value, outArg(sum));
    return sum;
}

/*!
 Integral of the scalar profile s (repeated map) over a boundary: int s * (d . n) dA,
 and the area weighted mean outward unit normal of the boundary.
 */
double profileFlux(DomainConstPtr_Type domain, int flag, MultiVectorConstPtr_Type sRep, vec_dbl_Type direction){

    int dim = domain->getDimension();
    vec2D_dbl_ptr_Type phi;
    vec_dbl_ptr_Type weights = Teuchos::rcp(new vec_dbl_Type(0));
    Helper::getPhi(phi, weights, dim-1, domain->getFEType(), 2);
    Teuchos::ArrayRCP<const SC> s = sRep->getData(0);

    double flux = 0.;
    std::vector<BoundaryFace> faces = getBoundaryFaces(domain, flag);
    for (int f=0; f<faces.size(); f++) {
        double dn = 0.;
        for (int d=0; d<dim; d++)
            dn += direction[d] * faces[f].normal[d];
        for (int w=0; w<weights->size(); w++)
            for (int i=0; i<faces[f].nodes.size(); i++)
                flux += weights->at(w) * faces[f].scaling * phi->at(w).at(i) * s[ faces[f].nodes[i] ] * dn;
    }
    return sumAll(domain, flux);
}

vec_dbl_Type meanOutwardNormal(DomainConstPtr_Type domain, int flag){

    int dim = domain->getDimension();
    std::vector<BoundaryFace> faces = getBoundaryFaces(domain, flag);
    vec_dbl_Type normal(dim, 0.);
    double norm = 0.;
    for (int d=0; d<dim; d++) {
        for (int f=0; f<faces.size(); f++)
            normal[d] += faces[f].scaling * faces[f].normal[d]; // scaling is proportional to the face area
        normal[d] = sumAll(domain, normal[d]);
        norm += normal[d] * normal[d];
    }
    TEUCHOS_TEST_FOR_EXCEPTION(norm <= 0., std::runtime_error, "No boundary faces with flag " << flag);
    for (int d=0; d<dim; d++)
        normal[d] /= std::sqrt(norm);
    return normal;
}

/// Volumetric flow rate Q = int u . n dA over a boundary (u on the repeated vector field map)
double velocityFlux(DomainConstPtr_Type domain, int flag, MultiVectorConstPtr_Type uRep){

    int dim = domain->getDimension();
    vec2D_dbl_ptr_Type phi;
    vec_dbl_ptr_Type weights = Teuchos::rcp(new vec_dbl_Type(0));
    Helper::getPhi(phi, weights, dim-1, domain->getFEType(), 2);
    Teuchos::ArrayRCP<const SC> u = uRep->getData(0);

    double flux = 0.;
    std::vector<BoundaryFace> faces = getBoundaryFaces(domain, flag);
    for (int f=0; f<faces.size(); f++)
        for (int w=0; w<weights->size(); w++)
            for (int i=0; i<faces[f].nodes.size(); i++)
                for (int d=0; d<dim; d++)
                    flux += weights->at(w) * faces[f].scaling * phi->at(w).at(i) * u[ dim * faces[f].nodes[i] + d ] * faces[f].normal[d];
    return sumAll(domain, flux);
}

/// Adds the outlet traction -P * int phi_i n dA to f (repeated vector field map)
void addPressureLoad(DomainConstPtr_Type domain, int flag, double P, MultiVectorPtr_Type fRep){

    int dim = domain->getDimension();
    vec2D_dbl_ptr_Type phi;
    vec_dbl_ptr_Type weights = Teuchos::rcp(new vec_dbl_Type(0));
    Helper::getPhi(phi, weights, dim-1, domain->getFEType(), 2);
    Teuchos::ArrayRCP<SC> f = fRep->getDataNonConst(0);

    std::vector<BoundaryFace> faces = getBoundaryFaces(domain, flag);
    for (int f_=0; f_<faces.size(); f_++)
        for (int w=0; w<weights->size(); w++)
            for (int i=0; i<faces[f_].nodes.size(); i++)
                for (int d=0; d<dim; d++)
                    f[ dim * faces[f_].nodes[i] + d ] -= P * weights->at(w) * faces[f_].scaling * phi->at(w).at(i) * faces[f_].normal[d];
}

// ############################################################################
// Navier-Stokes with resistance outlets
// ############################################################################

/*!
 Navier-Stokes problem with a resistance boundary condition on every outlet:
 (rho*nu*grad(u) - p I) n = -P n,  P = P_distal + R * Q,  Q = int u . n dA.
 The load is added to the residual; the Jacobian is unchanged.
 Explicit:  Q of the solution at the start of the time step (as in FSI).
 Iterative: Q of the current nonlinear iterate.
 */
class NavierStokesResistance : public NavierStokes<SC,LO,GO,NO> {

public:
    typedef NavierStokes<SC,LO,GO,NO> NavierStokes_Type;
    using NavierStokes_Type::calculateNonLinResidualVec;

    NavierStokesResistance( const DomainConstPtr_Type &domainVelocity, std::string FETypeVelocity,
                            const DomainConstPtr_Type &domainPressure, std::string FETypePressure,
                            ParameterListPtr_Type parameterList, std::vector<Outlet> outlets ):
    NavierStokes_Type( domainVelocity, FETypeVelocity, domainPressure, FETypePressure, parameterList ),
    outlets_( parameterList->sublist("Parameter").get("Resistance Outlets",true) ? outlets : std::vector<Outlet>() ),
    iterative_( parameterList->sublist("Parameter").get("Resistance Coupling","Explicit") == "Iterative" ),
    loadTime_(-1.)
    {
        if (this->comm_->getRank() == 0) {
            flowRateFile_.open( parameterList->sublist("Parameter").get("Flow Rate Output","flowRates.txt").c_str() );
            flowRateFile_ << "# time";
            for (int k=0; k<outlets_.size(); k++)
                flowRateFile_ << " Q_" << outlets_[k].flag << " P_" << outlets_[k].flag;
            flowRateFile_ << std::endl;
        }
    }

    virtual void calculateNonLinResidualVec(std::string type="standard", double time=0.) const{

        NavierStokes_Type::calculateNonLinResidualVec(type, time);

        if (outlets_.empty()) // Resistance Outlets = false: do-nothing outlets as in unsteadyNavierStokes
            return;

        if (iterative_ || time != loadTime_)
            assembleOutletLoad(time);

        // The load belongs to the spatial operator, which is scaled with coeff_ in time-dependent problems
        double coeff = this->coeff_.size() > 0 ? this->coeff_[0][0] : 1.;
        if (!type.compare("standard")){
            this->residualVec_->getBlockNonConst(0)->update(-coeff, *outletLoad_, 1.);
            this->bcFactory_->setVectorMinusBC( this->residualVec_, this->solution_, time );
        }
        else if(!type.compare("reverse")){
            this->residualVec_->getBlockNonConst(0)->update(coeff, *outletLoad_, 1.);
            this->bcFactory_->setBCMinusVector( this->residualVec_, this->solution_, time );
        }
    }

private:

    void assembleOutletLoad(double time) const{

        DomainConstPtr_Type domain = this->getDomain(0);

        MultiVectorPtr_Type uRep = Teuchos::rcp( new MultiVector_Type( domain->getMapVecFieldRepeated() ) );
        uRep->importFromVector( this->solution_->getBlock(0), false );

        MultiVectorPtr_Type fRep = Teuchos::rcp( new MultiVector_Type( domain->getMapVecFieldRepeated() ) );
        fRep->putScalar(0.);

        if (this->comm_->getRank() == 0 && time != loadTime_)
            flowRateFile_ << time;
        for (int k=0; k<outlets_.size(); k++) {
            double Q = velocityFlux(domain, outlets_[k].flag, uRep);
            double P = outlets_[k].distalPressure + outlets_[k].resistance * Q;
            addPressureLoad(domain, outlets_[k].flag, P, fRep);
            if (this->verbose_)
                std::cout << " Resistance outlet " << outlets_[k].flag << ": Q = " << Q << ", P = " << P << std::endl;
            if (this->comm_->getRank() == 0 && time != loadTime_)
                flowRateFile_ << " " << Q << " " << P;
        }
        if (this->comm_->getRank() == 0 && time != loadTime_)
            flowRateFile_ << std::endl;

        outletLoad_ = Teuchos::rcp( new MultiVector_Type( domain->getMapVecFieldUnique() ) );
        outletLoad_->putScalar(0.);
        outletLoad_->exportFromVector( fRep, false, "Add" );
        loadTime_ = time;
    }

    std::vector<Outlet> outlets_;
    bool iterative_;
    mutable MultiVectorPtr_Type outletLoad_;
    mutable double loadTime_;
    mutable std::ofstream flowRateFile_;
};

int main(int argc, char *argv[]) {
    typedef MeshPartitioner<SC,LO,GO,NO> MeshPartitioner_Type;
    typedef Teuchos::RCP<Domain<SC,LO,GO,NO> > DomainPtr_Type;

    // MPI boilerplate
    Tpetra::ScopeGuard tpetraScope (&argc, &argv); // initializes MPI
    Teuchos::RCP<const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm();

    bool verbose (comm->getRank() == 0);
    if (verbose) {
        std::cout << "###############################################################" << std::endl;
        std::cout << "########### Unsteady Navier-Stokes realistic geometry #########" << std::endl;
        std::cout << "###############################################################" << std::endl;
    }

    // Command Line Parameters
    Teuchos::CommandLineProcessor myCLP;

    string xmlProblemFile = "parametersProblem.xml";
    myCLP.setOption("problemfile",&xmlProblemFile,".xml file with Inputparameters.");
    string xmlPrecFile = "parametersPrec.xml";
    myCLP.setOption("precfile",&xmlPrecFile,".xml file with Inputparameters.");
    string xmlSolverFile = "parametersSolver.xml";
    myCLP.setOption("solverfile",&xmlSolverFile,".xml file with Inputparameters.");

    string xmlPrecFileLaplace = "parametersPrecLaplace.xml";
    myCLP.setOption("precfilelaplace",&xmlPrecFileLaplace,".xml file with Inputparameters for the inflow profile.");
    string xmlSolverFileLaplace = "parametersSolverLaplace.xml";
    myCLP.setOption("solverfilelaplace",&xmlSolverFileLaplace,".xml file with Inputparameters for the inflow profile.");
    string metadataFile = "simulation_metadata.txt";
    myCLP.setOption("metadata",&metadataFile,"metadata file with density, viscosity, flags, inflow rates and resistances.");

    myCLP.recogniseAllOptions(true);
    myCLP.throwExceptions(false);
    Teuchos::CommandLineProcessor::EParseCommandLineReturn parseReturn = myCLP.parse(argc,argv);
    if(parseReturn == Teuchos::CommandLineProcessor::PARSE_HELP_PRINTED) {
        return EXIT_SUCCESS;
    }

    Teuchos::RCP<StackedTimer> stackedTimer =  rcp(new StackedTimer("Unsteady Navier-Stokes realistic",true));
    TimeMonitor::setStackedTimer(stackedTimer);

    {
        ParameterListPtr_Type parameterListProblem = Teuchos::getParametersFromXmlFile(xmlProblemFile);

        ParameterListPtr_Type parameterListPrec = Teuchos::getParametersFromXmlFile(xmlPrecFile);

        ParameterListPtr_Type parameterListSolver = Teuchos::getParametersFromXmlFile(xmlSolverFile);

        int 		dim				= parameterListProblem->sublist("Parameter").get("Dimension",3);
        std::string feTypeV = parameterListProblem->sublist("Parameter").get("Discretization Velocity","P2");
        std::string feTypeP = parameterListProblem->sublist("Parameter").get("Discretization Pressure","P1");
        string		meshType = parameterListProblem->sublist("Parameter").get("Mesh Type","unstructured");
        string      profileMode = parameterListProblem->sublist("Parameter").get("Inflow Profile Mode","Read");
        string      profileFile = parameterListProblem->sublist("Parameter").get("Inflow Profile File","inflowProfile");

        TEUCHOS_TEST_FOR_EXCEPTION(meshType != "unstructured", std::logic_error, "This example is only for unstructured meshes.");

        // Metadata: density, viscosity, flags, inflow rates, resistances
        Metadata metadata = readMetadata(metadataFile);
        parameterListProblem->sublist("Parameter").set("Density", metadata.density);
        parameterListProblem->sublist("Parameter").set("Viscosity", metadata.viscosity); // kinematic viscosity
        metadata.inlets[0].ramp = parameterListProblem->sublist("Parameter").get("Inflow ramp time", 0.);

        if (verbose) {
            cout << "-- Metadata " << metadataFile << ": density " << metadata.density << ", kinematic viscosity " << metadata.viscosity << endl;
            for (int k=0; k<metadata.outlets.size(); k++)
                cout << "   outlet " << metadata.outlets[k].name << " (flag " << metadata.outlets[k].flag << "): R = Rp + Rd = "
                     << metadata.outlets[k].resistance << " (C = " << metadata.outlets[k].C << " not used), distal pressure "
                     << metadata.outlets[k].distalPressure << endl;
        }

        ParameterListPtr_Type parameterListAll(new Teuchos::ParameterList(*parameterListProblem)) ;
        parameterListAll->setParameters(*parameterListPrec);
        parameterListAll->setParameters(*parameterListSolver);

        Teuchos::RCP<Teuchos::Time> totalTime(Teuchos::TimeMonitor::getNewCounter("main: Total Time"));
        Teuchos::RCP<Teuchos::Time> buildMesh(Teuchos::TimeMonitor::getNewCounter("main: Build Mesh"));
        Teuchos::RCP<Teuchos::Time> solveTime(Teuchos::TimeMonitor::getNewCounter("main: Solve problem time"));

        {
            DomainPtr_Type domainPressure;
            DomainPtr_Type domainVelocity;

            Teuchos::TimeMonitor totalTimeMonitor(*totalTime);
            {
                Teuchos::TimeMonitor buildMeshMonitor(*buildMesh);
                if (verbose)
                    cout << "-- Building Mesh ..." << flush;

                domainPressure.reset( new Domain<SC,LO,GO,NO>( comm, dim ) );
                domainVelocity.reset( new Domain<SC,LO,GO,NO>( comm, dim ) );

                MeshPartitioner_Type::DomainPtrArray_Type domainP1Array(1);
                domainP1Array[0] = domainPressure;

                ParameterListPtr_Type pListPartitioner = sublist( parameterListProblem, "Mesh Partitioner" );
                MeshPartitioner<SC,LO,GO,NO> partitionerP1 ( domainP1Array, pListPartitioner, "P1", dim );

                partitionerP1.readAndPartition();

                if (feTypeV=="P2")
                    domainVelocity->buildP2ofP1Domain( domainPressure );
                else
                    domainVelocity = domainPressure;
            }
            domainVelocity->exportNodeFlags();

            // ####################
            // Inflow profile: -Laplace(s) = 1, s = 0 on the walls, natural BC on inlets and outlets.
            // Computed once and stored ("Compute"), then read in for every simulation ("Read").
            if (profileMode == "Compute" || profileMode == "Compute and Run") {
                ParameterListPtr_Type parameterListLaplace(new Teuchos::ParameterList(*parameterListProblem));
                parameterListLaplace->setParameters(*Teuchos::getParametersFromXmlFile(xmlPrecFileLaplace));
                parameterListLaplace->setParameters(*Teuchos::getParametersFromXmlFile(xmlSolverFileLaplace));

                Teuchos::RCP<BCBuilder<SC,LO,GO,NO> > bcFactoryLaplace( new BCBuilder<SC,LO,GO,NO>( ) );
                for (int i=0; i<metadata.wallFlags.size(); i++)
                    bcFactoryLaplace->addBC(zeroDirichlet, metadata.wallFlags[i], 0, domainVelocity, "Dirichlet", 1);

                Laplace<SC,LO,GO,NO> laplace( domainVelocity, feTypeV, parameterListLaplace, false );
                laplace.addRhsFunction(oneFunc);
                laplace.addBoundaries(bcFactoryLaplace);
                laplace.initializeProblem();
                laplace.assemble();
                laplace.setBoundaries();
                laplace.solve();

                MultiVectorConstPtr_Type solutionLaplace = laplace.getSolution()->getBlock(0);

                HDF5Export<SC,LO,GO,NO> exporter(domainVelocity->getMapUnique(), profileFile);
                exporter.writeVariablesHDF5("solution", solutionLaplace);
                exporter.closeExporter();

                // The ParaView exporter writes its own <name>.h5 file. We use a different name, otherwise it overwrites the stored profile.
                Teuchos::RCP<ExporterParaView<SC,LO,GO,NO> > exPara(new ExporterParaView<SC,LO,GO,NO>());
                exPara->setup(profileFile + "_paraview", domainVelocity->getMesh(), feTypeV);
                exPara->addVariable(solutionLaplace, "s", "Scalar", 1, domainVelocity->getMapUnique());
                exPara->save(0.0);
                exPara->closeExporter();

                if (profileMode == "Compute") {
                    if (verbose)
                        cout << "-- Inflow profile stored in " << profileFile << ".h5" << endl;
                    return EXIT_SUCCESS;
                }
            }

            MultiVectorConstPtr_Type solutionLaplace;
            {
                HDF5Import<SC,LO,GO,NO> importer(domainVelocity->getMapUnique(), profileFile);
                MultiVectorConstPtr_Type solutionImported = importer.readVariablesHDF5("solution");
                solutionLaplace = Teuchos::rcp( new MultiVector_Type( solutionImported ) );
                importer.closeImporter();
            }
            MultiVectorPtr_Type solutionLaplaceRep = Teuchos::rcp( new MultiVector_Type( domainVelocity->getMapRepeated() ) );
            solutionLaplaceRep->importFromVector( solutionLaplace, false );

            // ####################
            Teuchos::RCP<BCBuilder<SC,LO,GO,NO> > bcFactory( new BCBuilder<SC,LO,GO,NO>( ) );

            // Walls
            for (int i=0; i<metadata.wallFlags.size(); i++) {
                if (dim==2)
                    bcFactory->addBC(zeroDirichlet2D, metadata.wallFlags[i], 0, domainVelocity, "Dirichlet", dim);
                else if (dim==3)
                    bcFactory->addBC(zeroDirichlet3D, metadata.wallFlags[i], 0, domainVelocity, "Dirichlet", dim);
            }

            // Inlets with flow rate
            for (int i=0; i<metadata.inlets.size(); i++) {
                Inlet& inlet = metadata.inlets[i];

                // inflow direction: inward mean normal of the inlet
                vec_dbl_Type direction = meanOutwardNormal(domainVelocity, inlet.flag);
                for (int d=0; d<dim; d++)
                    direction[d] *= -1.;

                // F = flux of s*d into the domain, so that the flux of u = Q/F * s * d is Q
                double F = -profileFlux(domainVelocity, inlet.flag, solutionLaplaceRep, direction);
                TEUCHOS_TEST_FOR_EXCEPTION(!(F > 0.), std::runtime_error, "Inflow profile is zero on inlet " << inlet.flag << ". Check wall flags and " << profileFile << ".h5");

                std::vector<double> parameter_vec(7, 0.);
                parameter_vec[0] = 1. / F;
                for (int d=0; d<dim; d++)
                    parameter_vec[1+d] = direction[d];
                parameter_vec[4] = inlet.ramp;
                parameter_vec[5] = inlet.times.size();
                parameter_vec[6] = inlet.times.empty() ? inlet.flowRate : inlet.period;
                parameter_vec.insert(parameter_vec.end(), inlet.times.begin(), inlet.times.end());
                parameter_vec.insert(parameter_vec.end(), inlet.rates.begin(), inlet.rates.end());

                if (verbose)
                    cout << "-- Inlet " << inlet.flag << ": flow rate at end of ramp " << flowRate(inlet.ramp, &parameter_vec[0]) << ", profile flux " << F << endl;

                if (dim==2)
                    bcFactory->addBC(flowRateInflow2D, inlet.flag, 0, domainVelocity, "Dirichlet", dim, parameter_vec, solutionLaplace);
                else if (dim==3)
                    bcFactory->addBC(flowRateInflow3D, inlet.flag, 0, domainVelocity, "Dirichlet", dim, parameter_vec, solutionLaplace);
            }
            // Outlets: resistance boundary condition in NavierStokesResistance

            NavierStokesResistance navierStokes( domainVelocity, feTypeV, domainPressure, feTypeP, parameterListAll, metadata.outlets );

            navierStokes.addBoundaries(bcFactory);

            navierStokes.initializeProblem();

            navierStokes.assemble();

            navierStokes.setBoundariesRHS();

            DAESolverInTime<SC,LO,GO,NO> daeTimeSolver(parameterListAll, comm);
            SmallMatrix<int> defTS(2);
            defTS[0][0] = 1;
            defTS[0][1] = 1;
            defTS[1][0] = 0;
            defTS[1][1] = 0;

            daeTimeSolver.defineTimeStepping(defTS);

            daeTimeSolver.setProblem(navierStokes);

            daeTimeSolver.setupTimeStepping();

            {
                Teuchos::TimeMonitor solveTimeMonitor(*solveTime);
                daeTimeSolver.advanceInTime();
            }

            navierStokes.infoParameter();

        }
    }

    Teuchos::TimeMonitor::report(cout);
    stackedTimer->stop("Unsteady Navier-Stokes realistic");
	StackedTimer::OutputOptions options;
	options.output_fraction = options.output_histogram = options.output_minmax = true;
	stackedTimer->report((std::cout),comm,options);

    return EXIT_SUCCESS;
}
