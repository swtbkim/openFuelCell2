/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Sangwoo Kim, Korea Institute of Energy Research
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "overallReaction.H"
#include "phaseModel.H"

// Rgas and F are the file-scope constants of standard.C, which NernstModels.C
// includes ahead of this file, as for fixedValue.C.

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
Foam::nernstModels::overallReaction<Thermo, OtherThermo>::overallReaction
(
    const phaseModel& phase1,
    const phaseModel& phase2,
    const dictionary& dict
)
:
    NernstModel<Thermo, OtherThermo>(phase1, phase2, dict),
    phase1_(phase1),
    deltaH0_(dict.getOrDefault<scalar>("deltaH0", 285830.0)),
    deltaS0_(dict.getOrDefault<scalar>("deltaS0", 163.3)),
    nElectrons_(dict.getOrDefault<scalar>("nElectrons", 2.0)),
    split_(dict.getOrDefault<scalar>("split", 1.0)),
    pRef_(dict.getOrDefault<scalar>("pRef", 101325.0))
{
    if (nElectrons_ <= 0 || pRef_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "overallReaction nElectrons and pRef must be greater than zero,"
            << " got nElectrons = " << nElectrons_ << ", pRef = " << pRef_
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
Foam::nernstModels::overallReaction<Thermo, OtherThermo>::~overallReaction()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Thermo, class OtherThermo>
void Foam::nernstModels::overallReaction<Thermo, OtherThermo>::correct()
{
    this->deltaH() *= 0.0;
    this->deltaS() *= 0.0;

    const word water = phaseModel::water;

    scalarField& nernst = this->operator()();
    scalarField Qrxn(nernst.size(), 1.0);

    const scalarField& p = this->thermo_.p();
    const scalarField& T = this->thermo_.T();

    const scalarField pRatio(p/pRef_);

    // Activity of the gas species of this electrode. The cell voltage below
    // replaces the half-cell enthalpy and entropy sums, so no species
    // thermodynamic data is accumulated here.
    forAllConstIter(HashTable<scalar>, this->rxnList(), iter)
    {
        const word& nameI = iter.key();

        if (nameI != "e" && nameI != water)
        {
            scalar stoiCoeffI = this->rxnList()[nameI];

            const scalarField& X = phase1_.X(nameI);

            Qrxn *= Foam::pow
            (
                Foam::max(X, this->residualY())*pRatio,
                stoiCoeffI
            );
        }
    }

    const scalar n = this->rxnList()["e"];

    forAll(nernst, cellI)
    {
        const scalar Ecell
            = (deltaH0_ - T[cellI]*deltaS0_)/(nElectrons_*F);

        nernst[cellI] = split_*Ecell
            + Rgas*T[cellI]*Foam::log(Qrxn[cellI])/n/F;
    }

    Info<< "Nernst " << this->operator()().mesh().name()
        << ": min = " << Foam::min(this->operator()().primitiveField())
        << ", mean = " << Foam::average(this->operator()().primitiveField())
        << ", max = " << Foam::max(this->operator()().primitiveField())
        << endl;
}


// ************************************************************************* //
