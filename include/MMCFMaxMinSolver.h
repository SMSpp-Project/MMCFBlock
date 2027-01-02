/*--------------------------------------------------------------------------*/
/*------------------------ File MMCFMaxMinSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class MMCFMaxMinSolver, a Solver of MMCFBlock that
 * computes the max-min fair (lexicographically max-min) rates of the
 * commodities by a sequence of Linear Programs, moving from one to the next
 * by Modification of the same Block.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __MMCFMaxMinSolver
 #define __MMCFMaxMinSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <limits>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "MMCFBlock.h"

#include "OneVarConstraint.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup MMCFMaxMinSolver_CLASSES Classes in MMCFMaxMinSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS MMCFMaxMinSolver -------------------------*/
/*--------------------------------------------------------------------------*/
/// the max-min fair rates of the commodities of an MMCFBlock
/** The MMCFMaxMinSolver class implements the Solver interface for the
 * max-min fair allocation of an MMCFBlock: each commodity k with demand
 * \f$ D_k > 0 \f$, i.e., each pair of an origin and a destination of a
 * commodity of the MMCFBlock, is given a rate \f$ X_k \in [ 0 , D_k ] \f$
 * (the flow it sends from the former to the latter) so that the vector of
 * the rates, sorted increasingly, is lexicographically maximal among those
 * of the feasible multicommodity flows; this vector is unique. It is
 * computed by the exact algorithm of Danna, Mandal and Singh (2012), "A
 * practical algorithm for balancing the max-min fairness and throughput
 * objectives in traffic engineering", Proceedings of IEEE INFOCOM 2012,
 * 846-854, that solves the sequence of Linear Programs
 *
 * \f[
 *  (P_i) \quad \max \Big\{ \, t \;:\; t \leq X_k \;\; k \in U \;,\;
 *    t_{h(k)} \leq X_k \;\; k \notin U \;,\; X_k \leq D_k \;,\;
 *    X \mbox{ feasible} \, \Big\} \;,
 * \f]
 *
 * U being the commodities whose rate is not yet fixed and \f$ t_{h(k)} \f$
 * the value of the problem at which k has been fixed (frozen); after each
 * \f$ (P_i) \f$, of value \f$ t_i \f$, the commodities of U whose row
 * \f$ t \leq X_k \f$ has a nonzero dual are frozen at \f$ t_i \f$. This
 * test is sufficient for k not to get more than \f$ t_i \f$ in any optimal
 * solution, and at least one row passes it, since the duals of these rows
 * sum to the coefficient 1 of t; the steps in which the rows of the
 * blocking commodities do not all pass it have the same \f$ t_i \f$.
 *
 * With intSearch == 1 each step is preceded by a search for the commodities
 * that get their whole demand: the largest d among the distinct demands
 * such that all the commodities of U can get \f$ \min \{ d , D_k \} \f$ is
 * found by exponential and then binary search, each probe being the
 * feasibility problem with \f$ t \geq d \f$ and the commodities of U with
 * \f$ D_k < d \f$ given \f$ D_k \f$, and the commodities of U with \f$ D_k
 * \leq d \f$ are frozen at \f$ D_k \f$ (the "binary and linear" algorithm
 * of the same paper, whose number of Linear Programs grows with the number
 * of saturated arcs and only logarithmically with that of the
 * commodities).
 *
 * A commodity of the MMCFBlock may have one origin and several
 * destinations, or the converse (and not several of both), each pair
 * having as demand the smaller of the two deficits and as rate its flow in
 * a flow decomposition: without individual capacities on the arcs, the
 * pairs that share the origin give the same rates whether they are one
 * commodity or one each, and the former has as many flow variables per arc
 * as there are origins rather than pairs.
 *
 * All the Linear Programs are the same Block, built once out of the
 * MMCFBlock and owned by the MMCFMaxMinSolver: an AbstractBlock R with no
 * Variable and no Objective of its own, whose sub-Block are an AbstractBlock
 * T and the copy S of the MMCFBlock with slack arcs through a hub node z
 * [see MMCFBlock::get_slack_copy()], whose costs are all zero. The slack
 * arc of a pair k of an origin o and a destination d is z -> d if its
 * commodity has one origin and o -> z otherwise, its flow \f$ s_k \f$
 * being the demand that k does not send, so that \f$ X_k = D_k - s_k \f$.
 * T has the variable t, its bounds \f$ d \leq t \leq \max_k D_k \f$
 * (group "Bound"; d is 0 save in the probes) and the Objective \f$ \min -t
 * \f$; R has the rows \f$ s_k + t \leq D_k \f$ (group "Rate"), which link
 * T and S. Freezing k at \f$ r \f$ makes the right-hand side of its row
 * \f$ D_k + \max_h D_h \f$, so that it constrains nothing but stays a
 * \f$ \leq \f$ row (a Lagrangian Solver supports no other change), and
 * the capacity of its slack arc \f$ D_k - r \f$, i.e., two changes of
 * bounds, which an inner Solver that re-optimizes applies to the
 * problem it has, starting from its previous solution, which stays
 * feasible.
 *
 * The inner Solver, registered to R, is the first Solver of the
 * BlockSolverConfig whose filename is the string parameter strInnerBSC,
 * with its ComputeConfig: any CDASolver giving the dual values of the rows,
 * e.g., a :MILPSolver, or a LagrangianDualSolver, which relaxes the rows
 * "Rate" and, with intRecursive, the mutual capacity constraints of S, so
 * that its components are T and the MCFBlock of S; this is possible because
 * R has the shape it requires. The value t of \f$ (P_i) \f$ is the lower
 * bound of the inner Solver [see Solver::get_lb()], hence, with a Lagrangian
 * Solver, the rates are exact up to its accuracy, and dblFreezeTol has to
 * be larger than the relative error of its multipliers. The pairs of U
 * whose row has a dual larger in absolute value than dblFreezeTol times
 * the largest one of the rows of U are frozen: the duals of these rows sum
 * up to 1, and a solution in the relative interior of the optimal face
 * (that of an interior point method with no crossover, or of a Lagrangian
 * Solver) shares that among all the pairs at the level, so that an
 * absolute threshold would freeze one pair per Linear Program once they
 * are more than its inverse. They are frozen at the
 * level that the primal solution of the inner Solver certifies, as in the
 * Newton method below: its flows, divided by the largest ratio
 * \f$ \rho \geq 1 \f$ between the load of an arc and its capacity, or
 * between the flow of a commodity and its individual capacity, send
 * \f$ (D_k - s_k) / \rho \f$ to each pair, and the level is the smallest
 * of these over the pairs of U if it differs from t by more than
 * dblLevelTol \f$ \max\{ 1 , t \} \f$, t otherwise (so that a simplex
 * method, whose solution is feasible within its tolerances, gives t). This
 * keeps an inexact inner Solver (e.g., an interior point method with no
 * crossover) from freezing the pairs above \f$ t_i \f$, whose excess would
 * sum up level after level until a Linear Program is empty; the level may
 * also be above t, if the inner Solver ends with kLowPrecision and its
 * lower bound is short of the value of its primal solution. Such a Solver
 * may still end a Linear Program with kLowPrecision and bounds that do not
 * certify its value [see dblLevelTol], or with a primal solution in which a
 * frozen pair loses more than dblLevelTol \f$ \max\{ 1 , D_k \} \f$ of
 * its rate: then the same Linear Program is solved by the Solver of
 * strFallbackBSC, on a copy of its own, and the pairs are frozen by its
 * duals; if the rates of the frozen pairs are not routable, each is
 * lowered by dblLevelTol \f$ \max\{ 1 , rate \} \f$ (in the Linear
 * Programs that follow too), and compute() returns kLowPrecision. With no
 * strFallbackBSC compute() fails. An inner Solver with no primal
 * solution freezes at t, which is logged. R is built, and the inner
 * Solver attached to it, by the first compute() after the Block or the
 * BlockSolverConfig is set and after any Modification of the MMCFBlock.
 * Unless intScratch is set, the same inner Solver solves all the Linear
 * Programs, each one starting from the solution of the previous one.
 *
 * With intSearch == 2 the levels are computed by Lagrangian duality on the
 * capacities alone, along the lines of the max concurrent flow (Shahrokhi
 * and Matula (1990), "The maximum concurrent flow problem", Journal of the
 * ACM 37(2), 318-334). For a level t, the vector \f$ r(t) \f$ gives
 * \f$ r_k(t) = \min\{ t , D_k \} \f$ to the commodities of U and their
 * frozen rate \f$ \bar{s}_k \f$ to the others, and
 *
 * \f[
 *  V(t) = \min \Big\{ \, \sum_k v_k \;:\; \mbox{each pair } k
 *    \mbox{ sends } r_k(t) - v_k \,,\; v_k \geq 0 \,,\;
 *    \mbox{capacities} \, \Big\}
 * \f]
 *
 * is the demand that cannot be sent, so that the level is
 * \f$ t^* = \max\{ t : V(t) = 0 \} \f$, which is \f$ t_i \f$ if no
 * commodity of U has \f$ D_k < t_i \f$ and otherwise also does the search
 * of intSearch == 1. V(t) is the slack copy S alone, its slack arcs costing
 * 1, the other arcs 0, the arcs of the hub and those whose individual
 * capacity is not below the mutual one uncapacitated, and the deficits of
 * each MCFBlock giving \f$ r(t) \f$; the inner Solver is registered to S,
 * and with a LagrangianDualSolver that relaxes the mutual capacity
 * constraints its components are the MCFBlock of S, uncapacitated min-cost
 * flow problems. For any multipliers \f$ \mu \geq 0 \f$ of the
 * capacities \f$ \kappa \f$, with the potentials of the MCFBlock
 * giving \f$ w_k \leq \min\{ 1 , \delta_k(\mu) \} \f$, \f$
 * \delta_k(\mu) \f$ the distance between the origin and the destination
 * of k with lengths \f$ \mu \f$ on the arcs open to its commodity,
 *
 * \f[
 *  \ell_\mu(t) = \sum_k r_k(t) w_k - \kappa^\top \mu \leq V(t)
 * \f]
 *
 * is nondecreasing in t, hence its root \f$ t^+(\mu) \f$ is an upper
 * bound on \f$ t^* \f$. Each level is found by the Newton (Dinkelbach)
 * method from the right: starting from the root of the multipliers of the
 * previous level, or from the largest demand of U, the inner Solver gives
 * the multipliers at \f$ t_j \f$ and \f$ t_{j+1} = t^+(\mu_j) \f$,
 * which ends in finitely many steps if the multipliers are optimal (W.
 * Dinkelbach (1967), "On nonlinear fractional programming", Management
 * Science 13(7), 492-498). The lower bound comes from the primal solution
 * of the inner Solver (the convex combination of the flows of the
 * components, for a LagrangianDualSolver): its flows on the original
 * arcs, divided by the largest ratio \f$ \rho \geq 1 \f$ between the
 * load of an arc and its capacity, send to each pair \f$ (r_k - v_k) /
 * \rho \f$, which gives \f$ t_{lo} \f$ if the frozen commodities lose at
 * most dblLevelTol of their rate. The level is \f$ t_{lo} \f$, once
 * \f$ \Delta = t_{hi} - t_{lo} \leq \f$ dblLevelTol \f$ \max\{ 1 ,
 * t_{lo} \} \f$; the commodities of U with \f$ D_k \leq t_{lo} \f$ are
 * frozen at their demand, and, with the multipliers of \f$ t_{hi} \f$,
 * \f$ U' \f$ the others and F the frozen ones,
 *
 * \f[
 *  \sigma_k \leq t_{lo} + \frac{ \kappa^\top \mu - \sum_{h \in F}
 *   \bar{s}_h w_h - t_{lo} \sum_{h \in U'} w_h }{ w_k }
 * \f]
 *
 * for each k of \f$ U' \f$ and every routable \f$ \sigma \f$ that
 * gives at least \f$ t_{lo} \f$ to \f$ U' \f$, hence also for the max-min
 * fair rates: k is frozen at \f$ t_{lo} \f$ if this is at most dblFreezeTol
 * \f$ \max\{ 1 , t_{lo} \} \f$ above it (the numerator taken at least
 * \f$ 10^{-12} \max\{ 1 , \kappa^\top \mu \} \f$, so that a \f$ w_k
 * \f$ of the order of the rounding freezes nothing). If none would be,
 * the certificate of \f$ t_{hi} \f$ being that of a step at a larger t,
 * one more step is done at \f$ t_{hi} \f$, the one Newton would do next,
 * and compute() fails if still no commodity is frozen. With \f$ \Delta = 0
 * \f$ the test is essentially \f$ w_k > 0 \f$, i.e., every path of k has
 * an arc of positive price, the rule of Nace,
 * Doan, Klopfenstein and Bashllari (2008), "Max-min fairness in
 * multi-commodity flows", Computers & Operations Research 35(2), 557-573,
 * which is the water-filling of Radunovic and Le Boudec (2007), "A unified
 * framework for max-min and min-max fairness with applications", IEEE/ACM
 * Transactions on Networking 15(5), 1073-1083, if the multipliers have
 * maximal support; when they do not, a later level has the same value and
 * freezes the others, its Newton method starting from the largest demand
 * of U. The multipliers are the absolute values of the duals of the mutual
 * capacity constraints of S, and the potentials those of the flow
 * conservation constraints of its MCFBlock, so that the inner Solver has to
 * give both at the same point (with a BundleSolver, intFrcLstSS 1); a step
 * that ends with kLowPrecision (as a bundle method near
 * \f$ t^* \f$, where \f$ V(t) = 0 \f$ leaves no relative accuracy) is
 * used as well, since any multipliers give a valid upper bound and any
 * primal solution, scaled, a valid lower one. A value of \f$ \ell \f$
 * counts as positive only above \f$ 10^{-9} \f$ times the size of its
 * terms, a root below the previous level by more than dblLevelTol is
 * ignored, and a root of the multipliers of the previous level is not used
 * as a start if it is not above that level by more than dblLevelTol.
 *
 * The parameters, besides intLogVerb (one line per Linear Program, or per
 * Newton step, on the log if positive, and one per frozen commodity if
 * larger than 1), are
 *
 * - intSearch [0]: 0 for the linear algorithm, 1 for the binary and linear
 *   one, 2 for the Newton method on the Lagrangian dual of the capacities;
 *
 * - intScratch [0]: if 1, each Linear Program is solved by an inner Solver
 *   that has solved none before, made out of the BlockSolverConfig as the
 *   first one and registered to R in place of the previous one, so that it
 *   loads R as it is and starts with nothing of the previous solves (e.g.,
 *   with no basis); the Linear Programs, hence the rates, are the same, and
 *   only the work of the inner Solver changes (this is the reference
 *   against which re-optimization is measured);
 *
 * - dblFreezeTol [1e-6]: a commodity is frozen if the absolute value of
 *   the dual of its row is larger than this times the largest one of the
 *   rows of U (the largest is frozen in any case); with intSearch == 2,
 *   the largest error on the rate of a frozen commodity, relative to
 *   \f$ \max\{ 1 , t_{lo} \} \f$. A pair is frozen if this holds for the
 *   certificate of \f$ t_{hi} \f$ or for any certificate kept [see
 *   intNewtonArchive];
 *   the gap of a certificate being about \f$ C \Delta \f$ plus the error
 *   of the step, some pair is frozen once \f$ \Delta \leq \f$
 *   dblFreezeTol \f$ \max\{ 1 , t_{lo} \} w_{\max} / C \f$, which is
 *   what the steps that close a level aim at;
 *
 * - dblLevelTol [1e-6]: a step whose inner Solver returns kLowPrecision is
 *   used only if the bounds it gives on the optimal value \f$ v \f$ of the
 *   Linear Program, \f$ \underline{v} \leq v \leq \bar{v} \f$ (get_lb()
 *   and get_ub()), are both finite and
 *   \f$ \bar{v} - \underline{v} \leq \varepsilon \max\{ 1 ,
 *   |\underline{v}| \} \f$, with \f$ \varepsilon \f$ this; otherwise
 *   compute() fails, unless with intSearch < 2 the Solver of
 *   strFallbackBSC solves the Linear Program again; also the distance from
 *   the value of the Linear Program beyond which a linear step freezes at
 *   the level that its primal solution certifies, relative to
 *   \f$ \max\{ 1 , t \} \f$, and the largest loss of the frozen
 *   commodities in it, relative to \f$ \max\{ 1 , D_k \} \f$; with
 *   intSearch == 2, the largest \f$ \Delta \f$ of a level relative to \f$
 *   \max\{ 1 , t_{lo} \} \f$, compute() failing if a Newton step does not
 *   decrease \f$ t_{hi} \f$ before, and the largest loss of the frozen
 *   commodities in the primal solution that gives \f$ t_{lo} \f$. The level is
 *   closed only when, besides, some pair of U is frozen by the rule of
 *   dblFreezeTol; otherwise the Newton method goes on at \f$ t_{hi} \f$ with a
 *   tighter accuracy, or by bisection [see intNewtonRetry, intNewtonBisect,
 *   intNewtonClose], since with inexact steps \f$ \Delta \leq \f$ dblLevelTol
 *   \f$ \max\{ 1 , t_{lo} \} \f$ does not make the gap small enough for any
 *   pair;
 *
 * - intNewtonArchive [0], intNewtonRetry [0], intNewtonBisect [0],
 *   intNewtonClose [0], dblNewtonAcc [0], dblNewtonSigma [0]: the inexact
 *   Newton steps of intSearch == 2, their certificates and the way a level
 *   is closed (see each of them below); with all 0, the defaults, each
 *   Newton step uses the configured accuracy of the inner Solver and a
 *   level is closed as said above;
 *
 * - intNewtonCut [0]: the cutoff of the Newton steps with dblNewtonSigma
 *   > 0, 0 for that of dblNewtonSigma, 1 for none before the first
 *   certificate and 0.1 \f$ ( t_j - t_{lo} ) C \f$ after it, with no
 *   margin (a parameter to compare the two rules);
 *
 * - strInnerBSC [""]: the filename of the BlockSolverConfig of the inner
 *   Solver;
 *
 * - strFallbackBSC [""]: the filename of the BlockSolverConfig of the
 *   Linear Program of intNewtonClose == 2, and of max_level() with
 *   intSearch == 2; with intSearch < 2, of the Linear Program of a linear
 *   step whose inner Solver fails as said above.
 *
 * After compute() the rates are given by get_rates(), the value of each
 * linear step (level) by get_levels(), the number of compute() of the
 * inner Solver (Linear Programs, or Newton steps) by get_num_LP(), the
 * iterations of the inner Solver by get_elapsed_iterations(), and
 * get_var_solution() writes the flows of the last feasible Linear Program,
 * which are max-min fair, divided by its \f$ \rho \f$, so that they are within
 * the capacities, into the Variable of the MMCFBlock (if it has them); with
 * intSearch == 2, those of the last primal solution, divided by its \f$ \rho
 * \f$, or those of the Linear Program of intNewtonClose == 2 if a level was
 * closed by it last. The demand of each pair is given by get_demands(), the
 * \f$ \Delta \f$ of each level by get_level_gaps(), how it was closed by
 * get_level_closings(), and the certificates of a Newton step rejected by
 * get_rejected_certificates(); max_level() solves the Linear Program of the
 * linear method with some pairs fixed at given rates, with which a run can be
 * checked level by level. */

class MMCFMaxMinSolver : public Solver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/

 using Vec_double = std::vector< double >;  ///< a vector of double

 /// public enum for the int parameters of MMCFMaxMinSolver
 enum int_par_type_MMS {
  intSearch = intLastAlgPar ,  ///< 0 linear, 1 binary, 2 Newton
  intScratch ,                 ///< a new inner Solver for each LP

  intNewtonArchive , ///< certificates kept across the Newton steps
  /**< With intSearch == 2, the number k of the last certificates
   * \f$ ( w , \kappa^\top \mu ) \f$ with \f$ \ell > 0 \f$ that are kept,
   * w and \f$ \kappa^\top \mu \f$ coming from the same multipliers: each
   * gives a lower bound on \f$ V( t ) \f$ for every t and every set of
   * frozen pairs, by weak duality, and a level starts from the lowest of
   * their roots above the previous level; the freezing uses them all [see
   * dblFreezeTol]. A certificate enters only if \f$ \ell( t_j ) \f$ agrees
   * with the dual value of the inner Solver within four times the
   * tolerance of the test, both being at the same multipliers. The
   * bound \f$ w_h \leq \min\{ 1 , \delta_h( \mu ) \} \f$ holds because
   * with intSearch == 2 the components are uncapacitated: build() lifts
   * every individual capacity, which it requires not below the mutual one.
   * With 0, the default, only the certificate of \f$ t_{hi} \f$ is kept. */

  intNewtonRetry , ///< Newton steps of a level repeated at the same t
  /**< With intSearch == 2, the most Newton steps of a level that are
   * repeated: a step that does not lower \f$ t_{hi} \f$ is repeated at the
   * same t if it ended with kStopIter, kStopTime or kLowPrecision, and once
   * with the accuracy of dblNewtonAcc divided by 100 if it ended with kOK;
   * a step at \f$ t_{hi} \f$ once \f$ \Delta \leq \f$ dblLevelTol
   * \f$ \max\{ 1 , t_{lo} \} \f$ with no pair to freeze (a closing step,
   * with the accuracy of dblNewtonAcc) counts as well. The repetition with
   * no cutoff of a step that ended with kCutOff and no dual solution [see
   * dblNewtonSigma] does not count. The budget is per level: it is reset
   * when a level starts, not by the progress, so that with it the end of a
   * level is practical rather than guaranteed, as the steps that make
   * progress are not counted. With 0, the default, and intNewtonBisect and
   * intNewtonClose 0, a step with no progress makes compute() fail. */

  intNewtonBisect , ///< bisection steps of a level
  /**< With intSearch == 2, the most steps of a level at
   * \f$ t = ( t_{lo} + t_{hi} ) / 2 \f$, done once intNewtonRetry is spent
   * (or at once after a kCutOff with no progress): a certificate lowers
   * \f$ t_{hi} \f$, a primal solution with \f$ V( t ) = 0 \f$ raises
   * \f$ t_{lo} \f$. A budget per level, as intNewtonRetry; 0, the
   * default, is none. */

  intNewtonClose , ///< how a level is closed when its budgets are spent
  /**< With intSearch == 2, what a level does once intNewtonRetry and
   * intNewtonBisect are spent with no pair frozen: 0, the default, fails,
   * as compute() does without them; 1 closes the level at \f$ t_{lo} \f$,
   * freezing at least the free pair of largest weight of the best
   * certificate, and compute() returns kLowPrecision; 2 closes it at the
   * value of the Linear Program of the linear method (intSearch == 0)
   * given the frozen pairs, solved by the Solver of strFallbackBSC, and
   * freezes the pairs as the linear method does [see dblFreezeTol]; if the
   * frozen rates are not routable, each is lowered by dblLevelTol
   * \f$ \max\{ 1 , rate \} \f$ in that Linear Program only. With 2 and no
   * strFallbackBSC the level is closed as with 1. How each level was
   * closed is given by get_level_closings(). */

  intNewtonCut , ///< the cutoff rule of the Newton steps (a test parameter)
  /**< With intSearch == 2 and dblNewtonSigma > 0: 0, the default, gives the
   * inner Solver the cutoff and the margin of dblNewtonSigma; 1 gives no
   * cutoff before the first certificate and \f$ c_j = 0.1 ( t_j - t_{lo} )
   * C \f$ after it, with no margin, only if \f$ c_j > \varepsilon_j + 2
   * \cdot 10^{-9} \max\{ 1 , \sum_h r_h \} \f$. It is there to measure
   * the two rules on the same instances. */

  intLastMMSPar  ///< first allowed int parameter for derived classes
  };

 /// public enum for the double parameters of MMCFMaxMinSolver
 enum dbl_par_type_MMS {
  dblFreezeTol = dblLastAlgPar ,  ///< threshold of a freeze
  dblLevelTol ,                   ///< certified gap of a kLowPrecision step

  dblNewtonAcc ,   ///< accuracy of a Newton step, as a fraction
  /**< With intSearch == 2 and a positive value \f$ \alpha \f$, each Newton
   * step asks the inner Solver for the accuracy
   * \f$ \varepsilon_j = \max\{ \alpha \lambda \max\{ 1 , t_j \} C ,
   * \varepsilon_0 \} \f$ on \f$ V( t_j ) \f$, both as dblAbsAcc and as
   * \f$ \min\{ \varepsilon_j , 0.1 \} \f$ as dblRelAcc (a relative
   * accuracy of 1 or more turns the tests on \f$ 1 - \f$ dblRelAcc of a
   * bundle method upside down), with \f$ \lambda \f$ =
   * dblLevelTol, \f$ C = \sum_{h \in U} w_h \f$ the weights of the best
   * certificate and \f$ \varepsilon_0 \f$ the smaller of the dblAbsAcc and
   * of the dblRelAcc the inner Solver was configured with. If the dual
   * value returned were within \f$ \varepsilon \f$ of \f$ V( t_j ) \f$,
   * the root of the new \f$ \ell \f$ would be off by about
   * \f$ \varepsilon / C' \f$, \f$ C' \f$ its slope, i.e., about
   * \f$ \alpha \lambda \max\{ 1 , t_j \} \f$ if \f$ C' \geq C \f$ and
   * \f$ C / C' \f$ times that otherwise; this is an estimate, not a bound,
   * since the stopping test of a bundle method with unbounded multipliers
   * does not certify \f$ V( t_j ) - \bar{\phi} \leq \varepsilon \f$.
   * Before the first certificate,
   * and with a certificate whose C is below 1e-9, \f$ C = |U| \f$. The
   * closing steps of a level (a Newton step at \f$ t_{hi} \f$ once
   * \f$ t_{hi} - t_{lo} \f$ is within dblLevelTol and no commodity
   * freezes) use \f$ \max\{ \alpha \min\{ \lambda , \phi w_{max} / C \}
   * \max\{ 1 , t_j \} C , \varepsilon_0 \} \f$, \f$ \phi \f$ =
   * dblFreezeTol. With 0, the default, the configured accuracy is always
   * used. The values the inner Solver had are given back when compute()
   * ends. */

  dblNewtonSigma , ///< share of the bound a Newton step has to certify
  /**< With intSearch == 2 and \f$ \sigma \in ( 0 , 1 ) \f$, each Newton step
   * gives the inner Solver the cutoff (dblUpCutOff) \f$ L_j = 2 \cdot
   * 10^{-9} \max\{ 1 , 2 \sum_h \tilde{d}_h \} \f$ (\f$ \tilde{d}_h \f$
   * the demand of a free pair and the rate of a frozen one), at least
   * twice the tolerance by which \f$ \ell( t_j ) > 0 \f$ is tested for any
   * certificate, and, if it has one by that name, the margin
   * (dblCutOffGap of BundleSolver) \f$ ( 1 - \sigma ) / \sigma \f$: the
   * inner Solver stops
   * at a dual value \f$ \bar{\phi} \geq L_j \f$ whose predicted improvement
   * is at most \f$ ( 1 - \sigma ) / \sigma ( \bar{\phi} - L_j ) \f$, i.e.,
   * at a certificate worth about \f$ \sigma \f$ times the value its model
   * predicts, which is not a bound on \f$ V( t_j ) \f$ (W. Dinkelbach
   * (1967), with inexact steps). A
   * Solver that ignores dblCutOffGap stops at the first value beyond
   * \f$ L_j \f$, which is still a certificate. The inner Solver must give
   * the dual solution also when it stops at the cutoff: an exact Solver of
   * a Linear Program (HiGHS, say) may stop with none, and the step is
   * then repeated with no cutoff. The certificate is read from the
   * potentials that get_dual_solution() of the inner Solver writes in the
   * MCFBlock; a LagrangianDualSolver solves again there every component
   * not computed at the multipliers it returns
   * [see LagBFunction::computed_at_current_point()], so that they are
   * those of the multipliers whatever the exit. A certificate
   * is used only if \f$ \ell( t_j ) \f$ agrees with get_lb() of the inner
   * Solver within \f$ ( 4 \cdot 10^{-9} + \epsilon_c ) \max\{ 1 , s \}
   * \f$, \f$ s = \kappa^\top \mu + \sum \tilde{d} w \f$, i.e., 4 times
   * the tolerance of the test of \f$ \ell \f$ plus the accuracy of the
   * values the two come from: \f$ \epsilon_c \f$ is the dblRelAcc of the
   * inner Solver as configured plus the largest dblRelAcc of the Solvers
   * registered to the sub-Blocks of the slack copy (0 for those that have
   * none), since both values are computed by those Solvers at the same
   * multipliers, and only up to their accuracy [see intNewtonArchive].
   * A step stopped at the cutoff (kCutOff) adds \f$ g | \ell( t_j ) - L |
   * \f$, g and L the dblCutOffGap and dblUpCutOff of the inner Solver,
   * since with the margin g its bound is within that of the value at the
   * multipliers [see dblCutOffGap of BundleSolver].
   * The closing steps of a level have no cutoff.
   * With 0, the default, no cutoff and no margin. */

  dblLastMMSPar  ///< first allowed double parameter for derived classes
  };

 /// public enum for the string parameters of MMCFMaxMinSolver
 enum str_par_type_MMS {
  strInnerBSC = strLastAlgPar ,  ///< BlockSolverConfig of the inner one

  strFallbackBSC , ///< BlockSolverConfig of the Linear Program of a closing
  /**< The filename of the BlockSolverConfig whose first Solver solves the
   * Linear Program of intNewtonClose == 2 (a :MILPSolver, as
   * HiGHSMILPSolver in MMFLPBSCfg.txt), on a slack copy of its own built at
   * the first level closed so; with intSearch == 2 it is also the one of
   * max_level(), and with intSearch < 2 it solves again a Linear Program
   * that the inner Solver does not end within dblLevelTol (see the class
   * comment). "", the default, is none. */

  strLastMMSPar  ///< first allowed string parameter for derived classes
  };

 /// how each level was closed, in the order of get_levels()
 /** eClosed by the Newton method, or by the inner Solver of the linear
  * one, eForced by intNewtonClose == 1 (or 2 with no strFallbackBSC),
  * eFallback by the Linear Program of strFallbackBSC (that of
  * intNewtonClose == 2, or a linear step solved again), eFallbackRelaxed by
  * it with the rates of the frozen pairs lowered by dblLevelTol
  * max{1, rate}. */

 enum level_closing { eClosed = 0 , eForced , eFallback ,
                      eFallbackRelaxed };

/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
 /// constructor: no Block, no inner Solver

 MMCFMaxMinSolver( void ) : Solver() {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor: deletes the inner Block, Solver and BlockSolverConfig

 ~MMCFMaxMinSolver() override;

/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
 /// sets the Block, which compute() requires to be an MMCFBlock

 void set_Block( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;
 using Solver::get_str_par;

 /// sets the int parameters (see the class comment)

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the double parameters (see the class comment)

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the string parameters (see the class comment)
 /** Sets strInnerBSC and strFallbackBSC, reading the BlockSolverConfig out
  * of the file; std::invalid_argument is thrown if it is not one. */

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// any Modification of the MMCFBlock makes the next compute() rebuild R

 void add_Modification( sp_Mod & mod ) override {
  if( ! f_no_Mod )
   f_stale = true;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the log, which is also that of the inner Solver

 void set_log( std::ostream * log_stream = nullptr ) override {
  Solver::set_log( log_stream );
  if( f_lp.inner )
   f_lp.inner->set_log( log_stream );
  if( f_fb.inner )
   f_fb.inner->set_log( log_stream );
  }

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// computes the max-min fair rates (see the class comment)
 /** Returns kOK if all the commodities have been frozen, kError if the
  * Block is not an MMCFBlock, there is no inner Solver or the inner
  * Solver fails on a Linear Program that has a solution (the linear steps
  * have one, since giving 0 to every commodity of U is feasible); the inner
  * Solver ending a linear step with kLowPrecision is a failure unless its
  * bounds certify its value [see dblLevelTol], as it may be far from the
  * optimal one, and so is a frozen commodity that loses more than dblLevelTol
  * of its rate in the primal solution of a linear step, unless the Solver
  * of strFallbackBSC solves that Linear Program. It returns kLowPrecision
  * if all the commodities have been frozen but, with intSearch == 2, some
  * level was closed at \f$ t_{lo} \f$ by intNewtonClose, or, with
  * intSearch < 2, the rates of the frozen pairs were lowered in the Linear
  * Program of strFallbackBSC [see get_level_closings()]. The MMCFBlock is
  * read_lock()-ed for the whole call, unless the identity of the Solver
  * owns it already [see Block::is_owned_by()]: kBlockLocked is returned if
  * it cannot be. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/
 /// returns the smallest rate, \f$ t_0 \f$ (Inf if there is none)

 [[nodiscard]] OFValue get_var_value( void ) override {
  return( v_level.empty() ? Inf< OFValue >() : v_level.front() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the last compute() has frozen all the commodities

 [[nodiscard]] bool has_var_solution( void ) override {
  return( f_status == kOK );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the max-min fair flows into the Variable of the MMCFBlock

 void get_var_solution( Configuration * solc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the max-min fair rate of each pair
 /** The rates of the pairs of an origin and a destination, those of the
  * commodities in their order and, within one, by origin and then by
  * destination. */

 [[nodiscard]] const Vec_double & get_rates( void ) const {
  return( v_rate );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value \f$ t_i \f$ of each linear step

 [[nodiscard]] const Vec_double & get_levels( void ) const {
  return( v_level );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the demand of each pair, in the order of get_rates()

 [[nodiscard]] const Vec_double & get_demands( void ) const {
  return( v_dem );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns \f$ \Delta = t_{hi} - t_{lo} \f$ of each level
 /** In the order of get_levels(); with intSearch < 2, by how much the
  * level that the primal solution certifies is below the value of the
  * Linear Program, 0 if it is not, and 0 for a level closed by the Linear
  * Program of strFallbackBSC. */

 [[nodiscard]] const Vec_double & get_level_gaps( void ) const {
  return( v_gap );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// how each level was closed, in the order of get_levels()

 [[nodiscard]] const std::vector< level_closing > &
  get_level_closings( void ) const { return( v_closing ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the certificates rejected in the last compute()
 /** With intSearch == 2 and intNewtonArchive or dblNewtonSigma positive, a
  * certificate \f$ \ell( t_j ) \f$ is rejected if it differs from get_lb()
  * of the inner Solver by more than 4 times the tolerance of its test plus
  * the accuracy of the Solvers that compute them [see dblNewtonSigma]; each
  * rejection is also a line of the log. */

 [[nodiscard]] Index get_rejected_certificates( void ) const {
  return( f_rejected );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value of the Linear Program of the linear method
 /** The largest t such that every pair h with fixed[ h ] false gets at
  * least \f$ \min\{ t , D_h \} \f$ while every pair with fixed[ h ] true
  * gets at least rate[ h ], each pair at most its demand \f$ D_h \f$, i.e.,
  * the Linear Program of the linear method (intSearch == 0) with the
  * pairs fixed; \p rate and \p fixed are in the order of get_demands(),
  * and both empty mean all pairs free. It is solved by the inner Solver
  * with intSearch < 2 and by the Solver of strFallbackBSC with
  * intSearch == 2, on the structure that compute() uses, built here if
  * there is none (the pairs, hence the size of get_demands(), are only
  * known then); no level is recorded and get_rates() is not changed.
  * Returns -Inf if the Linear Program is empty, NaN if the structure
  * cannot be built (the Block is not an MMCFBlock, or the BlockSolverConfig
  * has no Solver) or the inner Solver fails; what new_first() throws goes
  * through, and std::invalid_argument is thrown if \p rate or \p fixed
  * are neither empty nor of the size of get_demands(), or if build()
  * throws it, and std::logic_error with intSearch == 2 and no
  * strFallbackBSC. */

 double max_level( const Vec_double & rate ,
                   const std::vector< bool > & fixed );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of Linear Programs solved by the last compute()

 [[nodiscard]] Index get_num_LP( void ) const { return( f_nlp ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the iterations of the inner Solver in the last compute()

 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_iter );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the inner Solver (nullptr if there is none)

 [[nodiscard]] Solver * get_inner_Solver( void ) const {
  return( f_lp.inner );
  }

/*----------------- METHODS FOR HANDLING THE PARAMETERS --------------------*/

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastMMSPar ) );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastMMSPar ) );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastMMSPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( ( par >= intSearch ) && ( par < intLastMMSPar ) )
   return( 0 );
  return( Solver::get_dflt_int_par( par ) );
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( ( par == dblFreezeTol ) || ( par == dblLevelTol ) )
   return( 1e-6 );
  if( ( par == dblNewtonAcc ) || ( par == dblNewtonSigma ) )
   return( 0 );
  return( Solver::get_dflt_dbl_par( par ) );
  }

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override {
  static const std::string empty;
  if( ( par == strInnerBSC ) || ( par == strFallbackBSC ) )
   return( empty );
  return( Solver::get_dflt_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( par == intSearch )
   return( f_search );
  if( par == intScratch )
   return( f_scratch );
  if( par == intNewtonArchive )
   return( f_narch );
  if( par == intNewtonRetry )
   return( f_nretry );
  if( par == intNewtonBisect )
   return( f_nbisect );
  if( par == intNewtonClose )
   return( f_nclose );
  if( par == intNewtonCut )
   return( f_ncut );
  if( par == intLogVerb )
   return( f_verb );
  return( Solver::get_int_par( par ) );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblFreezeTol )
   return( f_tol );
  if( par == dblLevelTol )
   return( f_lvl_tol );
  if( par == dblNewtonAcc )
   return( f_nacc );
  if( par == dblNewtonSigma )
   return( f_nsigma );
  return( Solver::get_dbl_par( par ) );
  }

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  if( par == strInnerBSC )
   return( f_bsc_name );
  if( par == strFallbackBSC )
   return( f_fb_name );
  return( Solver::get_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intSearch" )
   return( intSearch );
  if( name == "intScratch" )
   return( intScratch );
  if( name == "intNewtonArchive" )
   return( intNewtonArchive );
  if( name == "intNewtonRetry" )
   return( intNewtonRetry );
  if( name == "intNewtonBisect" )
   return( intNewtonBisect );
  if( name == "intNewtonClose" )
   return( intNewtonClose );
  if( name == "intNewtonCut" )
   return( intNewtonCut );
  return( Solver::int_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblFreezeTol" )
   return( dblFreezeTol );
  if( name == "dblLevelTol" )
   return( dblLevelTol );
  if( name == "dblNewtonAcc" )
   return( dblNewtonAcc );
  if( name == "dblNewtonSigma" )
   return( dblNewtonSigma );
  return( Solver::dbl_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  if( name == "strInnerBSC" )
   return( strInnerBSC );
  if( name == "strFallbackBSC" )
   return( strFallbackBSC );
  return( Solver::str_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 7 > pars = {
   "intSearch" , "intScratch" , "intNewtonArchive" , "intNewtonRetry" ,
   "intNewtonBisect" , "intNewtonClose" , "intNewtonCut" };
  if( ( idx >= intSearch ) && ( idx < intLastMMSPar ) )
   return( pars[ idx - intSearch ] );
  return( Solver::int_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 4 > pars = {
   "dblFreezeTol" , "dblLevelTol" , "dblNewtonAcc" , "dblNewtonSigma" };
  if( ( idx >= dblFreezeTol ) && ( idx < dblLastMMSPar ) )
   return( pars[ idx - dblFreezeTol ] );
  return( Solver::dbl_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::string par = "strInnerBSC";
  static const std::string fb = "strFallbackBSC";
  if( idx == strInnerBSC )
   return( par );
  if( idx == strFallbackBSC )
   return( fb );
  return( Solver::str_par_idx2str( idx ) );
  }

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*--------------------------- PROTECTED TYPES ------------------------------*/

 /// a parameter of solve() that is not given
 static constexpr double NaN = std::numeric_limits< double >::quiet_NaN();

 /// a Linear Program of the linear method, or the slack copy of Newton
 /** R, with the sub-Block T holding t and the slack copy S, the rows
  * \f$ s_h + t \leq D_h \f$, the bound on t and the Objective min -t,
  * the current right-hand sides and capacities of the slack arcs, and the
  * inner Solver made out of the first Solver of the BlockSolverConfig bsc
  * (not owned), registered to R. With intSearch == 2, f_lp has S and
  * the inner Solver of the Newton method only, registered to S. */

 struct LinearLP {
  AbstractBlock * R = nullptr;    ///< the Block of the LP
  AbstractBlock * T = nullptr;    ///< the sub-Block of R with t
  MMCFBlock * S = nullptr;        ///< the slack copy, a sub-Block of R
  ColVariable * t = nullptr;      ///< the variable t of R
  std::vector< FRowConstraint > * rows = nullptr;  ///< the rows of R
  BoxConstraint * bound = nullptr;  ///< the bound on t of R
  FRealObjective obj;             ///< the Objective of T
  Vec_double rhs;                 ///< the current right-hand side of a row
  Vec_double cap;                 ///< the current capacity of a slack arc
  BlockSolverConfig * bsc = nullptr;  ///< the BlockSolverConfig of inner
  Solver * inner = nullptr;       ///< the inner Solver
  bool used = false;              ///< true if inner has solved an LP
  };

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// builds the structure of compute() and attaches the inner Solver to it
 /** That is, f_lp, the pairs and, with intSearch == 2, the slack copy for
  * the Newton method. Returns false, leaving nothing built, if there is no
  * MMCFBlock or no BlockSolverConfig or no Solver in it; what new_first()
  * throws goes through, and std::invalid_argument is thrown if a commodity
  * has more than one origin and more than one destination. */

 bool build( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// a new Solver out of the first Solver of \p bsc, with its ComputeConfig
 /** It is created by the factory [see Solver::new_Solver()], whose
  * exceptions go through (e.g., std::invalid_argument if the Solver is not
  * in the build, nor built by the resolver of the core), as do those of its
  * constructor and of its ComputeConfig; nullptr is returned if \p bsc is
  * nullptr or has no Solver. */

 static Solver * new_first( const BlockSolverConfig * bsc );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the Variable of the slack copy \p S, with all the flow costs 0
 /** The infinite ones (the arcs closed to a commodity) are left as they
  * are. */

 static void zero_costs( MMCFBlock * S );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// builds R around the slack copy \p S and the inner Solver of \p L
 /** \p S has its Variable and zero costs [see zero_costs()], and the pairs
  * are those of build(); the inner Solver is \p inner, made out of \p bsc by
  * new_first(), which \p L then owns. */

 void build_lp( LinearLP & L , MMCFBlock * S , BlockSolverConfig * bsc ,
                Solver * inner );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// builds f_fb out of a new slack copy, returning false if it cannot
 /** False is returned if there is no strFallbackBSC or no Solver in it;
  * what new_first() throws goes through. */

 bool build_fallback( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// makes \p s the inner Solver of \p L, or a new one if it is nullptr
 /** The new one is made out of the BlockSolverConfig of \p L by
  * new_first(), std::logic_error being thrown if it has no Solver. It is
  * registered to R, or to S if there is no R. For the inner Solver of the
  * Newton method, its dblAbsAcc, dblRelAcc, dblUpCutOff and, if it has
  * one, dblCutOffGap are saved [see dblNewtonAcc]. */

 void new_inner( LinearLP & L , Solver * s = nullptr );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// deletes R (or S) and the inner Solver of \p L, if any

 static void drop_lp( LinearLP & L );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// deletes f_lp and f_fb

 void drop( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the state of pair h (an index into the rows) of \p L
 /** Sets the right-hand side of the row of h to \p rhs and the capacity of
  * its slack arc to \p cap, issuing a Modification only for what changes. */

 void set_state( LinearLP & L , Index h , double rhs , double cap );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// solves \p L, returning the status of the inner Solver
 /** With intScratch, a new inner Solver replaces the previous one if the
  * latter has already solved a Linear Program [see new_inner()]. Then the
  * inner Solver is given the accuracy \p acc (as dblAbsAcc, and
  * \f$ \min\{ acc , 0.1 \} \f$ as dblRelAcc), the cutoff \p cut
  * (dblUpCutOff) and the margin \p gap (dblCutOffGap, if it has one by
  * that name), each one only if not NaN [see dblNewtonAcc and
  * dblNewtonSigma]. */

 int solve( LinearLP & L , double acc = NaN , double cut = NaN ,
            double gap = NaN );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the double parameter \p name of the inner Solver of the Newton
 /// method, if it has one by that name

 void set_inner_par( const std::string & name , double value );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// gives the inner Solver of the Newton method back its saved values

 void restore_inner( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// true if status \p st of the inner Solver of \p L can be used
 /** kLowPrecision only if the bounds of the inner Solver certify its value
  * within dblLevelTol, which is logged otherwise. */

 bool accepted( LinearLP & L , int st );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// freezes at min{ t , D } the pairs of U with a nonzero dual in \p L
 /** Those whose row in \p L has a dual larger in absolute value than
  * dblFreezeTol times the largest one of the rows of U, or, if none has
  * and \p force, the one of largest. */

 void freeze_by_duals( LinearLP & L , double t , bool force = true );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value of the Linear Program of \p L with some pairs fixed
 /** As max_level(), with \p rate and \p fixed of the size of the pairs;
  * the status of the inner Solver is written in \p st. */

 double lp_level( LinearLP & L , const Vec_double & rate ,
                  const std::vector< bool > & fixed , int & st );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the search phase of intSearch == 1, returning false on failure

 bool search_phase( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the linear step, returning false on failure

 bool linear_step( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the Linear Program of f_fb given the frozen pairs, returning its value
 /** At the rates of the frozen pairs, or, if it is empty with them, at
  * those lowered by dblLevelTol \f$ \max\{ 1 , rate \} \f$, which are
  * then written in \p rr (empty otherwise); the status of its Solver is
  * written in \p st, and the value is as in lp_level(). */

 double fallback_lp( int & st , Vec_double & rr );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// a linear step done by the Linear Program of strFallbackBSC
 /** The step whose Linear Program was not accepted or whose primal
  * solution has a frozen pair lose more than dblLevelTol: the same Linear
  * Program solved by the Solver of strFallbackBSC [see fallback_lp()],
  * the pairs frozen by its duals; if the rates of the frozen pairs were
  * lowered they are those from now on, and compute() returns
  * kLowPrecision. Returns false if there is no strFallbackBSC, or its
  * Linear Program fails. */

 bool linear_fallback( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the deficits of the MCFBlock of S to r( t ) (intSearch == 2)
 /** A Modification is issued only for the MCFBlock whose deficits change. */

 void set_deficits( double t );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// reads the multipliers and the potentials of S into f_kmu and v_w
 /** f_kmu is \f$ \kappa^\top \mu \f$ and v_w[ h ] is the difference of
  * the potentials of the origin and of the destination of h in the
  * MCFBlock of its commodity, between 0 and 1, which is at most
  * \f$ \min\{ 1 , \delta_h(\mu) \} \f$. */

 void read_prices( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the root \f$ t^+ \f$ of \f$ \ell \f$ for \p w and \p kmu
 /** Returns Inf if \f$ \ell \leq 0 \f$ up to the largest demand of U. */

 double root( const Vec_double & w , double kmu ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value above which \f$ \ell \f$ counts as positive
 /** \f$ 10^{-9} \max\{ 1 , \kappa^\top \mu + \sum_k r_k(D) w_k \}
  * \f$, the size of the terms of \f$ \ell \f$ up to the largest demand
  * D, so that the rounding of the potentials certifies no level. */

 double ell_eps( const Vec_double & w , double kmu ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the relative accuracy of the dual value of the inner Solver
 /** \f$ \epsilon_c \f$ of the bilateral test [see dblNewtonSigma]: the
  * dblRelAcc of the inner Solver as configured, plus the largest dblRelAcc
  * of the Solvers registered to the sub-Blocks of the slack copy, each
  * read by name, 0 if not there. */

 double comp_acc( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the cutoff margin of the bilateral test of a step stopped at kCutOff
 /** \f$ g | \ell - L | \f$, with g the dblCutOffGap and L the dblUpCutOff
  * of the inner Solver, read by name, 0 if either is not there or g is
  * not finite and positive [see dblNewtonSigma]. */

 double cut_margin( double l ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// true if a commodity has been frozen since \p nfree were free
 /** Otherwise the level would be the same forever, and this is logged. */

 bool nfree_check( Index nfree ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// \f$ \ell( t ) \f$ for \p w and \p kmu

 double ell( double t , const Vec_double & w , double kmu ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the level that the primal solution of S at r( t ), or of R, certifies
 /** The flows of S are divided by \f$ \rho \f$ (saved in f_rho), which
  * with \p linear (R, whose deficits are the demands) also counts the
  * individual capacities; -Inf is returned if a frozen commodity loses more
  * than dblLevelTol \f$ \max\{ 1 , r_k \} \f$ of its rate, with \p linear
  * \f$ \max\{ 1 , D_k \} \f$, otherwise the largest \f$ \tau \leq t
  * \f$ such that each pair k of U gets at least \f$ \min\{ \tau , D_k
  * \} \f$, or with \p linear the smallest amount that a pair of U gets,
  * whatever t is. */

 double primal_lo( double t , bool linear = false );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// a level of intSearch == 2, returning false on failure

 bool newton_level( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// freezes the pairs of U that a level from \p t_lo to \p t_hi closes
 /** Those with demand at most \p dbound at their demand, then those that
  * the certificate of \f$ t_{hi} \f$, or any kept one [see
  * intNewtonArchive], prices within dblFreezeTol at \p t_lo. With
  * \p apply false nothing is frozen, and the number of pairs that would be
  * is returned (counting all those at their demand, if any, only). */

 Index freeze_newton( double t_lo , double dbound , bool apply );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// records a level of intSearch == 2

 void push_level( double t , double gap , level_closing how ) {
  v_level.push_back( t );
  v_gap.push_back( gap );
  v_closing.push_back( how );
  f_tlo = t;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// closes the level at \p t_lo, freezing at least one pair (intNewtonClose)
 /** Returns false if no pair can be frozen, i.e., with no certificate
  * pricing a pair of U. */

 bool newton_forced( double t_lo , double t_hi );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// closes the level by the Linear Program of intNewtonClose == 2
 /** As newton_forced() if there is no Solver of strFallbackBSC; returns
  * false if the Linear Program fails, or is empty also with the rates of
  * the frozen pairs lowered by dblLevelTol. */

 bool newton_fallback( double t_lo , double t_hi );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// adds the certificate v_w, f_kmu to the archive [see intNewtonArchive]

 void archive_certificate( void );

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 std::string f_bsc_name;           ///< filename of the BlockSolverConfig
 BlockSolverConfig * f_bsc = nullptr;  ///< the inner BlockSolverConfig
 std::string f_fb_name;            ///< filename of strFallbackBSC
 BlockSolverConfig * f_fb_bsc = nullptr;  ///< the one of strFallbackBSC

 int f_search = 0;                 ///< intSearch
 int f_scratch = 0;                ///< intScratch
 int f_narch = 0;                  ///< intNewtonArchive
 int f_nretry = 0;                 ///< intNewtonRetry
 int f_nbisect = 0;                ///< intNewtonBisect
 int f_nclose = 0;                 ///< intNewtonClose
 int f_ncut = 0;                   ///< intNewtonCut
 int f_verb = 0;                   ///< intLogVerb
 double f_tol = 1e-6;              ///< dblFreezeTol
 double f_lvl_tol = 1e-6;          ///< dblLevelTol
 double f_nacc = 0;                ///< dblNewtonAcc
 double f_nsigma = 0;              ///< dblNewtonSigma

 LinearLP f_lp;    ///< the structure of compute()
 LinearLP f_fb;    ///< the Linear Program of intNewtonClose == 2
 const LinearLP * f_xlp = nullptr;  ///< the one of the last solution
 double f_dmax = 0;                ///< the largest demand
 bool f_stale = true;              ///< true if f_lp has to be built anew

 double f_abs0 = 0;   ///< dblAbsAcc of the inner Solver of Newton
 double f_rel0 = 0;   ///< its dblRelAcc
 double f_cut0 = 0;   ///< its dblUpCutOff
 double f_gap0 = 0;   ///< its dblCutOffGap, if f_has_gap
 bool f_has_gap = false;  ///< true if it has a dblCutOffGap

 std::vector< Index > v_comm;   ///< the commodity of each row (pair)
 std::vector< Index > v_slack;  ///< the slack arc of each row
 Vec_double v_dem;   ///< the demand of each row
 std::vector< bool > v_free;  ///< true for the rows of U

 std::vector< Index > v_org;  ///< the origin of each row
 std::vector< Index > v_dst;  ///< the destination of each row
 std::vector< Index > v_ord;  ///< the rows by increasing demand
 double f_sgn = 1;   ///< the sign of the deficit of an origin in S
 Vec_double v_w;     ///< the prices of the rows at the last Newton step
 Vec_double v_wb;    ///< those of the multipliers of t_hi
 double f_kmu = 0;   ///< kappa^T mu at the last Newton step
 double f_kmub = 0;  ///< that of the multipliers of t_hi
 bool f_best = false;  ///< true if v_wb and f_kmub are there
 double f_tlo = 0;   ///< the lower bound of the level
 double f_rho = 1;   ///< the divisor of the last primal solution
 std::vector< Vec_double > v_arch_w;  ///< the w of the kept certificates
 Vec_double v_arch_kmu;  ///< their kappa^T mu
 Index f_arch_next = 0;  ///< where the next one goes in the archive
 Index f_rejected = 0;   ///< certificates rejected in the last compute()
 bool f_forced = false;  ///< true if a level was closed at t_lo, or
                         ///< frozen rates lowered by linear_fallback()

 Vec_double v_rate;  ///< the rate of each row (pair)
 Vec_double v_level; ///< the value of each linear step
 Vec_double v_gap;   ///< the Delta of each level
 std::vector< level_closing > v_closing;  ///< how each level was closed
 Vec_double v_dist;  ///< the distinct demands, increasing, 0 first
 Index f_feas = 0;   ///< index in v_dist of the last feasible probe
 Index f_nfree = 0;  ///< number of rows in U

 int f_status = kUnEval;  ///< status of the last compute()
 Index f_nlp = 0;         ///< Linear Programs solved by it
 long f_iter = 0;         ///< iterations of the inner Solver in it
 bool f_has_x = false;    ///< true if a Linear Program had a solution

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

 private:

/*-------------------------- PRIVATE METHODS -------------------------------*/

 SMSpp_insert_in_factory_h;  // insert MMCFMaxMinSolver in the factory

/*--------------------------------------------------------------------------*/

 };  // end( class( MMCFMaxMinSolver ) )

/** @} end( group( MMCFMaxMinSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* MMCFMaxMinSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File MMCFMaxMinSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
