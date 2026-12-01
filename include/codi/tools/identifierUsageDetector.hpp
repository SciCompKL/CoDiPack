/*
 * CoDiPack, a Code Differentiation Package
 *
 * Copyright (C) 2015-2026 Chair for Scientific Computing (SciComp), RPTU University Kaiserslautern-Landau
 * Homepage: http://scicomp.rptu.de
 * Contact:  Prof. Nicolas R. Gauger (codi@scicomp.uni-kl.de)
 *
 * Lead developers: Max Sagebaum, Johannes Blühdorn (SciComp, RPTU University Kaiserslautern-Landau)
 *
 * This file is part of CoDiPack (http://scicomp.rptu.de/software/codi).
 *
 * CoDiPack is free software: you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * CoDiPack is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 *
 * See the GNU General Public License for more details.
 * You should have received a copy of the GNU
 * General Public License along with CoDiPack.
 * If not, see <http://www.gnu.org/licenses/>.
 *
 * For other licensing options please contact us.
 *
 * Authors:
 *  - SciComp, RPTU University Kaiserslautern-Landau:
 *    - Max Sagebaum
 *    - Johannes Blühdorn
 *    - Former members:
 *      - Tim Albring
 */
#pragma once

#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_set>

#include "../config.h"
#include "../misc/macros.hpp"
#include "../tapes/interfaces/fullTapeInterface.hpp"
#include "../tapes/statementEvaluators/statementEvaluatorInterface.hpp"
#include "inputOutputHandleCallbackBase.hpp"

/** \copydoc codi::Namespace */
namespace codi {

  /**
   * @brief Checks whether the ids in a given list are used as lhs and/or rhs arguments in a tape.
   *
   * The constructor takes the list of ids to check, the flags \c rhsDetection and \c lhsDetection, and the tape that is
   * analyzed. The ids are saved to the unused sets for the rhs (if \c rhsDetection is true) and/or the lhs (if
   * \c lhsDetection is true).
   *
   * eval() iterates forward over the recorded tape and checks every lhs (output) and rhs (input) id of all statements
   * and low level functions. If an id is found in an unused set, it is moved to the corresponding used set.
   *
   * The results are available in \c lhsUsedIds, \c lhsUnusedIds, \c rhsUsedIds, and \c rhsUnusedIds. If a detection
   * is disabled, the sets for that side stay empty.
   *
   * Example:
   * \code{.cpp}
   *   codi::IdentifierUsageDetector<Tape> detector(ids, true, true, tape);  // rhs and lhs detection
   *   detector.eval();
   *   // Evaluate detector.rhsUnusedIds, ...
   * \endcode
   *
   * @tparam T_Tape  Tape on which the evaluation is applied.
   */
  template<typename T_Tape>
  struct IdentifierUsageDetector : public InputOutputHandleCallbackBase<T_Tape, IdentifierUsageDetector<T_Tape>> {
    public:
      using Tape = CODI_DD(T_Tape, CODI_DEFAULT_TAPE);  ///< See IdentifierUsageDetector.

      using Base = InputOutputHandleCallbackBase<T_Tape, IdentifierUsageDetector<T_Tape>>;  ///< Base class abbreviation.

    private:

      using Real = typename Tape::Real;
      using Identifier = typename Tape::Identifier;
      using EvalHandle = typename Tape::EvalHandle;

      using IdentifierSet = std::unordered_set<Identifier>;

      bool lhsDetection;
      bool rhsDetection;

    public:

      IdentifierSet lhsUsedIds = {};     ///< All ids that have been used at least once as an lhs.
      IdentifierSet lhsUnusedIds = {};   ///< All ids that have not been used at least once as an lhs.

      IdentifierSet rhsUsedIds = {};     ///< All ids that have been used at least once as an rhs.
      IdentifierSet rhsUnusedIds = {};   ///< All ids that have not been used at least once as an rhs.

      /// Constructor.
      CODI_INLINE IdentifierUsageDetector(std::vector<Identifier> const& ids, bool rhsDetection, bool lhsDetection, Tape& tape)
          : Base(tape), lhsDetection(lhsDetection), rhsDetection(rhsDetection) {

        if(lhsDetection) {
          lhsUnusedIds.insert(ids.begin(), ids.end());
        }

        if(rhsDetection) {
          rhsUnusedIds.insert(ids.begin(), ids.end());
        }
      }

      /// Perform the identifier usage analysis. See the class description for details.
      CODI_NO_INLINE void eval() {
        Base::tape.iterateForward(*this);
      }

      /// Update the input usage.
      CODI_INLINE void applyToInput(Identifier& id) {
        if(rhsDetection) {
          applyToId(rhsUsedIds, rhsUnusedIds, id);
        }
      }

      /// Update the output usage.
      CODI_INLINE void applyToOutput(Identifier& id) {
        if(lhsDetection) {
          applyToId(lhsUsedIds, lhsUnusedIds, id);
        }
      }

    private:

      CODI_INLINE void applyToId(IdentifierSet& used, IdentifierSet& unused, Identifier& id) {
        auto pos = unused.find(id);

        if(unused.end() != pos) {
          unused.erase(pos);
          used.insert(id);
        }
      }
  };
}
