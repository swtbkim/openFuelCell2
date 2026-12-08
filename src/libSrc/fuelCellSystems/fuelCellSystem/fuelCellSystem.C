/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fuelCellSystem.H"
#include "phaseSystem.H"
#include "HashPtrTable.H"
#include "patchToPatchInterpolation.H"
#include "regionTypeList.H"
#include "couplingModel.H"

// * * * * * * * * * * * * * * * Private functions * * * * * * * * * * * * * //

Foam::IOobject Foam::fuelCellSystem::createIOobject(const fvMesh& mesh) const
{
    IOobject io
    (
        "cellProperties",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

    if (io.typeHeaderOk<IOdictionary>(true))
    {
        Info<< "Get cell properties from " << io.name() << nl << endl;

        io.readOpt(IOobject::MUST_READ_IF_MODIFIED);
    }
    else
    {
        Info<< "No cell properties are provided... " << nl << endl;

        io.readOpt(IOobject::NO_READ);
    }

    return io;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fuelCellSystem::fuelCellSystem(const fvMesh& mesh)
:
    IOdictionary(createIOobject(mesh)),

    mesh_(mesh),

    T_
    (
        IOobject
        (
            "T",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),

    Qdot_(T_, dimEnergy/dimTime),

    dQdotdT_
    (
        IOobject
        (
            "dQdotdT",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            "zero",
            dimEnergy/dimVolume/dimTime/dimTemperature,
            0
        )
    ),

    k_
    (
        IOobject
        (
            "k",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),

    contErrCp_
    (
        IOobject
        (
            "contErrCp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            dimDensity/dimTime*dimSpecificHeatCapacity,
            Zero
        )
    ),

    Cp_
    (
        IOobject
        (
            "Cp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimSpecificHeatCapacity, Zero)
    ),

    rhoCp_
    (
        IOobject
        (
            "rhoCp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimDensity*dimSpecificHeatCapacity, Zero)
    ),

    rhoCpPhi_
    (
        IOobject
        (
            "rhoCpPhi",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            dimVelocity*dimDensity*dimSpecificHeatCapacity*dimArea,
            Zero
        )
    ),

    phi_
    (
        IOobject
        (
            "phi",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimVelocity*dimArea, Zero)
    ),

    TSecant_(mesh.nCells(), Zero),
    qSecant_(mesh.nCells(), Zero),
    cSecant_(mesh.nCells(), Zero),
    secantPrimed_(false),
    nCouplingIter_(-1),
    couplingTolerance_(-1)
{
    Info<< nl << "Creating regions: " << endl;
    regions_.reset(new regionTypeList(mesh_));
    coupling_ = couplingModel::New(mesh_, *this, regions_());
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fuelCellSystem::~fuelCellSystem()
{
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fuelCellSystem::correct()
{
    coupling_->correct();
}


void Foam::fuelCellSystem::setRDeltaT()
{
    regions_->setRDeltaT();
}


void Foam::fuelCellSystem::solve()
{
    // Read every step so edits to the main fvSolution apply at run time.
    const dictionary& controls = mesh_.solutionDict();

    const label nCouplingIter
        = controls.getOrDefault<label>("nCouplingIter", 3);
    if (nCouplingIter < 1)
    {
        FatalIOErrorInFunction(controls)
            << "nCouplingIter must be at least 1" << exit(FatalIOError);
    }

    const scalar tolerance
        = controls.getOrDefault<scalar>("couplingTolerance", 0);
    if (tolerance < 0)
    {
        FatalIOErrorInFunction(controls)
            << "couplingTolerance must be non-negative" << exit(FatalIOError);
    }

    if (nCouplingIter != nCouplingIter_ || tolerance != couplingTolerance_)
    {
        nCouplingIter_ = nCouplingIter;
        couplingTolerance_ = tolerance;
        Info<< "Coupling controls: nCouplingIter " << nCouplingIter
            << ", couplingTolerance " << tolerance << " V" << nl << endl;
    }

    coupling_->solve(nCouplingIter, tolerance);
}


void Foam::fuelCellSystem::solveThermal()
{
    Info<< "Solving for temperature:\n" << endl;

    // Only stabilising heat derivatives are implicit. The supplied derivative
    // holds current and reaction properties fixed; it is not a full Jacobian.
    // Anchor the source at the temperature used to evaluate this heat field.
    fvScalarMatrix E1Eqn
    (
        fvm::ddt(rhoCp_, T_) + fvm::div(rhoCpPhi_, T_)
        + fvm::SuSp(-fvc::div(rhoCpPhi_), T_)
        - fvm::laplacian(k_, T_) - Qdot_
        + fvm::SuSp(-dQdotdT_, T_) + dQdotdT_*T_
    );

    // Optional secant estimate of the heat-source derivative [W/(m3 K)].
    // Only its stabilizing part is added, anchored at the current T, so a
    // converged solution is unchanged. It is held where T changed by no more
    // than thermalSecantMinDeltaT [K].
    if (mesh_.solutionDict().getOrDefault<Switch>("thermalSecant", false))
    {
        const scalar minDeltaT = mesh_.solutionDict().getOrDefault<scalar>
        (
            "thermalSecantMinDeltaT",
            0.1
        );

        if (minDeltaT <= 0)
        {
            FatalIOErrorInFunction(mesh_.solutionDict())
                << "thermalSecantMinDeltaT must be positive"
                << exit(FatalIOError);
        }

        // Explicit heat source of this thermal solve [W/m3]
        const scalarField q(-Qdot_.source()/mesh_.V().field());

        if (secantPrimed_)
        {
            forAll(q, celli)
            {
                const scalar dT = T_[celli] - TSecant_[celli];

                if (mag(dT) > minDeltaT)
                {
                    cSecant_[celli] =
                        max(-(q[celli] - qSecant_[celli])/dT, scalar(0));
                }
            }
        }

        TSecant_ = T_.primitiveField();
        qSecant_ = q;
        secantPrimed_ = true;

        // Coefficient beyond the implicit part of dQdotdT [W/(m3 K)]
        volScalarField::Internal secantCoeff
        (
            IOobject("thermalSecantCoeff", mesh_.time().timeName(), mesh_),
            mesh_,
            dimensionedScalar(dQdotdT_.dimensions(), Zero)
        );

        secantCoeff.field() = max
        (
            cSecant_ - max(-dQdotdT_.primitiveField(), scalar(0)),
            scalar(0)
        );

        Info<< "Thermal secant: max coefficient = "
            << gMax(secantCoeff.field()) << endl;

        E1Eqn += fvm::Sp(secantCoeff, T_) - secantCoeff*T_();
    }

    E1Eqn.relax();

    E1Eqn.solve();

    Info<< "T"
        << ": min = " << gMin(T_.primitiveField())
        << ", mean = " << gAverage(T_.primitiveField())
        << ", max = " << gMax(T_.primitiveField()) << endl;
}


bool Foam::fuelCellSystem::isothermal() const
{
    return coupling_->isothermal();
}


void Foam::fuelCellSystem::mapToCell()
{
    //- T source, = 0

    Qdot_ *= 0.0;
    dQdotdT_ *= 0.0;

    Info<< "\nMap to cell \n" << endl;

    regions_->mapToCell(*this);
    coupling_->addHeat(*this);
}


void Foam::fuelCellSystem::mapFromCell()
{
    Info<< "\nMap from cell \n" << endl;

    regions_->mapFromCell(*this);
}


Foam::regionTypeList& Foam::fuelCellSystem::regions()
{
    return regions_();
}


// ************************************************************************* //
