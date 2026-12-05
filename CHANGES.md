This file describes changes in the Wedderga package.

## 4.12.2 (2026-12-05)

- Fix wrong results when the character table of a group orders its conjugacy
  classes differently from the group, or `Irr` does not start with the
  trivial character, as with the CCTab package. This affected
  `WedderburnDecomposition`, `SimpleAlgebraByCharacter`,
  `GaloisRepsOfCharacters`, `DefectGroupsOfPBlock` and
  `LocalIndicesOfCyclotomicAlgebra` (#114)

## 4.12.1 (2026-08-18)

- Make `DefiningGroupOfCyclotomicAlgebra` work without the SmallGrp package

## 4.12.0 (2026-08-11)

- Remove the GAPDoc dependency

## 4.11.3 (2025-12-26)

- Fix broken links in the manual

## 4.11.2 (2025-11-03)

- Remove the undocumented operations `SquareRootMod` and `SquaresMod` (#108)

## 4.11.1 (2025-07-07)

- Janitorial changes

## 4.11.0 (2025-06-16)

- Fix `IsDyadicSchurGroup` not recognising some dyadic Schur groups of type
  (QD,q) (#103)
- Fix `LocalIndexAtTwoByCharacter` when the simple component over the 2-split
  subextension is a matrix algebra over a field or a cyclic algebra
- Make `IsCommutative` for crossed products raise an error, as no method to
  check it is implemented

## 4.10.5 (2024-02-19)

- Janitorial changes

## 4.10.4 (2023-05-18)

- Janitorial changes

## 4.10.3 (2023-02-25)

- Janitorial changes

## 4.10.2 (2022-04-29)

- Janitorial changes

## 4.10.1 (2022-02-23)

- Janitorial changes

## 4.10.0 (2020-05-15)

- Add functions for cyclotomic algebras: `ReducingCyclotomicAlgebra`,
  `CyclotomicExtensionGenerator`, `KillingCocycle`, `AntiSymMatUpMat` and
  `GlobalSplittingOfCyclotomicAlgebra`
- Add character descent functions: `CharacterDescent`,
  `GlobalCharacterDescent`, `GaloisRepsOfCharacters`,
  `SimpleComponentByCharacterDescent` and
  `WedderburnDecompositionByCharacterDescent`
- Fix `DecomposeCyclotomicAlgebra` returning cyclotomic algebras with zero
  factor set for some inputs, and make it fail less often
- Fix `SchurIndexByCharacter` failing for a character given by its position,
  and fix `DefiningCharacterOfCyclotomicAlgebra` (#65)
- Make `LocalIndicesOfRationalSymbolAlgebra` return `fail` unless both
  arguments are -1 or positive primes

## 4.9.5 (2018-11-30)

## 4.9.4 (2018-09-15)

## 4.9.3 (2018-04-30)

## 4.9.2 (2018-02-17)

## 4.9.1 (2017-12-11)

## 4.9.0 (2017-11-21)

## 4.8.0 (2017-09-23)

## 4.7.3 (2015-09-18)

## 4.7.2 (2014-11-24)

## 4.7.1 (2014-11-07)

## 4.7.0 (2014-11-07)

## 4.6.5 (2014-10-28)

## 4.6.4 (2014-09-22)

## 4.6.3 (2014-09-21)

## 4.6.2 (2014-09-04)
