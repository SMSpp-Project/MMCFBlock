/*--------------------------------------------------------------------------*/
/*----------------------- File MMCFMaxMinSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MMCFMaxMinSolver class, a Solver of MMCFBlock that
 * computes the max-min fair rates of the commodities by a sequence of Linear
 * Programs.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>

#include "CDASolver.h"
#include "LinearFunction.h"
#include "MMCFMaxMinSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register MMCFMaxMinSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( MMCFMaxMinSolver );

/*--------------------------------------------------------------------------*/
/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
/*--------------------------------------------------------------------------*/

MMCFMaxMinSolver::~MMCFMaxMinSolver()
{
 drop();
 delete f_bsc;
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 drop();
 Solver::set_Block( block );
 v_rate.clear();
 v_level.clear();
 f_status = kUnEval;
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intSearch ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: intSearch "
                                  "must be 0, 1 or 2" ) );
   // the Block of intSearch == 2 is not that of the others
   if( ( value == 2 ) != ( f_search == 2 ) )
    drop();
   f_search = value;
   break;
  case( intScratch ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: intScratch "
                                  "must be 0 or 1" ) );
   f_scratch = value;
   break;
  case( intLogVerb ):
   f_verb = value;
   break;
  default:
   Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_par( idx_type par , double value )
{
 if( ( par != dblFreezeTol ) && ( par != dblLevelTol ) ) {
  Solver::set_par( par , value );
  return;
  }
 if( ! ( value >= 0 ) )
  throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: negative " +
                                dbl_par_idx2str( par ) ) );
 if( par == dblFreezeTol )
  f_tol = value;
 else
  f_lvl_tol = value;
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_par( idx_type par , std::string && value )
{
 if( par != strInnerBSC ) {
  Solver::set_par( par , std::move( value ) );
  return;
  }

 BlockSolverConfig * cfg = nullptr;
 if( ! value.empty() ) {
  auto c = Configuration::deserialize( value );
  cfg = dynamic_cast< BlockSolverConfig * >( c );
  if( ! cfg ) {
   delete c;
   throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: unable to "
                                 "create a BlockSolverConfig out of " +
                                 value ) );
   }
  }

 drop();
 delete f_bsc;
 f_bsc = cfg;
 f_bsc_name = std::move( value );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int MMCFMaxMinSolver::compute( bool changedvars )
{
 lock();

 // the lock is released also when the inner Solver throws
 struct Release
 {
  MMCFMaxMinSolver * s;
  ~Release() { s->unlock(); }
  } release{ this };

 v_level.clear();
 f_nlp = 0;
 f_iter = 0;
 f_has_x = false;

 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ! mb )
  return( f_status = kError );

 if( f_stale || ( ! f_R ) ) {
  drop();
  if( ! build() )
   return( f_status = kError );
  f_stale = false;
  }

 v_rate.assign( v_comm.size() , 0 );
 v_free.assign( v_comm.size() , true );
 f_nfree = v_comm.size();

 if( f_search == 2 ) {
  f_best = false;
  f_tlo = 0;
  while( f_nfree )
   if( ! newton_level() )
    return( f_status = kError );
  return( f_status = kOK );
  }

 // all the commodities in U, which brings R back to P_0 after a previous
 // compute(), by Modification of the rows and of the slack arcs
 f_bound->set_lhs( 0 );
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  set_state( h , v_dem[ h ] , v_dem[ h ] );

 v_dist.assign( 1 , 0 );
 v_dist.insert( v_dist.end() , v_dem.begin() , v_dem.end() );
 std::sort( v_dist.begin() , v_dist.end() );
 v_dist.erase( std::unique( v_dist.begin() , v_dist.end() ) , v_dist.end() );
 f_feas = 0;

 while( f_nfree ) {
  if( f_search ) {
   if( ! search_phase() )
    return( f_status = kError );
   if( ! f_nfree )
    break;
   }
  if( ! linear_step() )
   return( f_status = kError );
  }

 return( f_status = kOK );

 }  // end( MMCFMaxMinSolver::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::get_var_solution( Configuration * solc )
{
 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ( ! mb ) || ( ! f_S ) || ( ! f_has_x ) )
  return;

 // the flows of the arcs of the MMCFBlock, the first ones of the copy,
 // within the capacities [see primal_lo()]
 const double rho = ( f_search == 2 ) ? f_rho : 1;
 for( Index k = 0 ; k < mb->get_NComm() ; ++k )
  for( Index j = 0 ; j < mb->get_NArcs() ; ++j )
   if( auto x = mb->get_flow_variable( k , j ) )
    if( auto xs = f_S->get_flow_variable( k , j ) )
     x->set_value( xs->get_value() / rho );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::build( void )
{
 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ! ( mb && f_bsc ) )
  return( false );

 // the first Solver of the BlockSolverConfig that is in the factory
 const auto & names = f_bsc->get_SolverNames();
 const auto & cfgs = f_bsc->get_SolverConfigs();
 Index is = 0;
 while( ( is < names.size() ) && ( ! Solver::has_Solver( names[ is ] ) ) )
  ++is;
 if( is >= names.size() )
  return( false );

 // each commodity has one origin or one destination, so that the rate of
 // each pair of an origin and a destination of it (that of the flow of the
 // pair in a flow decomposition) is defined
 const Index nn = mb->get_NNodes();
 const auto & B = mb->get_B();
 for( Index k = 0 ; k < mb->get_NComm() ; ++k ) {
  Index no = 0 , nd = 0;
  for( Index i = 0 ; i < nn ; ++i )
   if( B[ k ][ i ] > 0 )
    ++no;
   else
    if( B[ k ][ i ] < 0 )
     ++nd;
  if( ( no > 1 ) && ( nd > 1 ) )
   throw( std::invalid_argument( "MMCFMaxMinSolver::build: commodity " +
                                 std::to_string( k ) + " has more than one "
                                 "origin and more than one destination" ) );
  }

 f_S = mb->get_slack_copy( 0 );
 if( f_search < 2 ) {
  f_R = new AbstractBlock();
  f_T = new AbstractBlock( f_R );
  f_R->add_nested_Block( f_T );
  f_R->add_nested_Block( f_S );
  }

 // the flow costs count for nothing in the Linear Programs: all zero, the
 // infinite ones (the arcs closed to a commodity) left as they are; the
 // MCFBlock exist once the Variable do
 f_S->generate_abstract_variables();
 for( Index k = 0 ; k < f_S->get_NComm() ; ++k ) {
  auto mcf = static_cast< MCFBlock * >( f_S->get_nested_Block( k ) );
  const auto & Ck = mcf->get_C();
  for( Index j = 0 ; j < Ck.size() ; ++j )
   if( ( Ck[ j ] != 0 ) && ( std::abs( Ck[ j ] ) < Inf< CNumber >() ) )
    mcf->chg_cost( 0 , j , eNoMod , eNoMod );
  }

 // the rows: one per pair of an origin o and a destination d of a
 // commodity k, in this order, its slack being the flow of k on the hub arc
 // z -> d if k has one origin, on o -> z otherwise [see
 // MMCFBlock::get_slack_copy()], its demand the smaller of the deficits
 const Index m = mb->get_NArcs();
 const auto & US = f_S->get_U();
 v_comm.clear();
 v_slack.clear();
 v_dem.clear();
 v_cap.clear();
 v_org.clear();
 v_dst.clear();
 for( Index k = 0 ; k < mb->get_NComm() ; ++k ) {
  Index no = 0;
  for( Index i = 0 ; i < nn ; ++i )
   if( B[ k ][ i ] > 0 )
    ++no;
  for( Index o = 0 ; o < nn ; ++o )
   if( B[ k ][ o ] > 0 )
    for( Index d = 0 ; d < nn ; ++d )
     if( B[ k ][ d ] < 0 ) {
      const Index j = ( no == 1 ) ? m + nn + d : m + o;
      v_comm.push_back( k );
      v_slack.push_back( j );
      v_dem.push_back( std::min( B[ k ][ o ] , - B[ k ][ d ] ) );
      v_cap.push_back( US[ k ][ j ] );
      v_org.push_back( o );
      v_dst.push_back( d );
      }
  }
 f_dmax = v_dem.empty() ? 0 :
          *std::max_element( v_dem.begin() , v_dem.end() );

 if( f_search == 2 ) {
  // V( t ): the slack arcs cost 1, the hub is uncapacitated and so are the
  // arcs whose individual capacity is not below the mutual one, which is
  // redundant
  const auto & U = mb->get_U();
  const auto & UT = mb->get_UTot();
  for( Index k = 0 ; k < f_S->get_NComm() ; ++k ) {
   auto mcf = static_cast< MCFBlock * >( f_S->get_nested_Block( k ) );
   const auto & Ck = mcf->get_C();
   for( Index j = 0 ; j < Ck.size() ; ++j ) {
    if( ! ( std::abs( Ck[ j ] ) < Inf< CNumber >() ) )
     continue;
    if( j < m ) {
     const double u = ( U.size() > k ) && ( U[ k ].size() > j ) ?
                      U[ k ][ j ] : Inf< FNumber >();
     if( ( u < Inf< FNumber >() ) && ( u < UT[ j ] ) )
      throw( std::invalid_argument( "MMCFMaxMinSolver::build: arc " +
                                    std::to_string( j ) + " has an "
                                    "individual capacity for commodity " +
                                    std::to_string( k ) + ", which "
                                    "intSearch 2 does not handle" ) );
     }
    mcf->chg_ucap( Inf< FNumber >() , j , eNoMod , eNoMod );
    }
   }
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   static_cast< MCFBlock * >( f_S->get_nested_Block( v_comm[ h ] ) )->
    chg_cost( 1 , v_slack[ h ] , eNoMod , eNoMod );

  // the sign of the deficit of an origin, which r( t ) is given with
  if( ! v_comm.empty() ) {
   auto mcf = static_cast< MCFBlock * >(
                                    f_S->get_nested_Block( v_comm.front() ) );
   f_sgn = mcf->get_B( v_org.front() ) < 0 ? -1 : 1;
   }

  v_ord.resize( v_comm.size() );
  std::iota( v_ord.begin() , v_ord.end() , Index( 0 ) );
  std::stable_sort( v_ord.begin() , v_ord.end() ,
                    [ & ]( Index a , Index b ) {
                     return( v_dem[ a ] < v_dem[ b ] ); } );
  v_w.assign( v_comm.size() , 0 );
  v_wb.assign( v_comm.size() , 0 );
  }

 f_S->generate_abstract_constraints();
 f_S->generate_objective();

 if( f_search == 2 ) {
  f_is = is;
  new_inner();
  return( true );
  }

 // t, in T
 auto tv = new std::vector< ColVariable >( 1 );
 f_T->add_static_variable( *tv , "t" );
 f_t = & tv->front();

 // s_k + t <= D_k
 f_rows = new std::vector< FRowConstraint >( v_comm.size() );
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  LinearFunction::v_coeff_pair coeffs( 2 );
  coeffs[ 0 ] = std::make_pair( f_S->get_flow_variable( v_comm[ h ] ,
                                                        v_slack[ h ] ) ,
                                double( 1 ) );
  coeffs[ 1 ] = std::make_pair( f_t , double( 1 ) );
  auto & row = ( *f_rows )[ h ];
  row.set_lhs( -Inf< double >() , eNoMod );
  row.set_rhs( v_dem[ h ] , eNoMod );
  row.set_function( new LinearFunction( std::move( coeffs ) , 0 ) , eNoMod );
  }
 f_R->add_static_constraint( *f_rows , "Rate" );

 // d <= t <= max_k D_k, with d = 0 save in the probes: t is bounded for
 // the Lagrangian subproblem of T, and neither bound cuts a level
 auto bv = new std::vector< BoxConstraint >( 1 );
 f_bound = & bv->front();
 f_bound->set_variable( f_t );
 f_bound->set_lhs( 0 , eNoMod );
 f_bound->set_rhs( f_dmax , eNoMod );
 f_T->add_static_constraint( *bv , "Bound" );

 // min -t
 LinearFunction::v_coeff_pair oc( 1 , std::make_pair( f_t , double( -1 ) ) );
 f_obj.set_function( new LinearFunction( std::move( oc ) , 0 ) , eNoMod );
 f_obj.set_sense( Objective::eMin , eNoMod );
 f_T->set_objective( & f_obj , eNoMod );

 v_rhs = v_dem;

 f_is = is;
 new_inner();

 return( true );

 }  // end( MMCFMaxMinSolver::build )

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::new_inner( void )
{
 // the new one is registered before the old one goes, so that R always has
 // a Solver and keeps sending its Modification
 const auto & names = f_bsc->get_SolverNames();
 const auto & cfgs = f_bsc->get_SolverConfigs();
 auto old = f_inner;

 // the ComputeConfig may create Solvers of its own, that the log is passed
 // to
 Block * top = f_R ? static_cast< Block * >( f_R ) : f_S;
 f_inner = Solver::new_Solver( names[ f_is ] );
 if( ( f_is < cfgs.size() ) && cfgs[ f_is ] )
  f_inner->set_ComputeConfig( cfgs[ f_is ] );
 top->register_Solver( f_inner );
 if( f_log )
  f_inner->set_log( f_log );
 f_used = false;

 if( old )
  top->unregister_Solver( old , true );
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::drop( void )
{
 if( f_R ) {
  f_R->unregister_Solvers( true );
  delete f_R;  // and the copy, its sub-Block
  }
 else
  if( f_S ) {
   f_S->unregister_Solvers( true );
   delete f_S;
   }
 f_R = nullptr;
 f_S = nullptr;
 f_T = nullptr;
 f_inner = nullptr;
 f_t = nullptr;
 f_rows = nullptr;
 f_bound = nullptr;
 f_stale = true;
 f_has_x = false;
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_state( Index h , double rhs , double cap )
{
 if( v_rhs[ h ] != rhs ) {
  ( *f_rows )[ h ].set_rhs( rhs );
  v_rhs[ h ] = rhs;
  }
 if( v_cap[ h ] != cap ) {
  // both Modification: a :MILPSolver of R reads the abstract
  // representation, an MCFSolver of the MCFBlock (a component of a
  // Lagrangian Solver) the physical one
  auto mcf = static_cast< MCFBlock * >( f_S->get_nested_Block( v_comm[ h ] ) );
  mcf->chg_ucap( cap , v_slack[ h ] , eModBlck , eModBlck );
  v_cap[ h ] = cap;
  }
 }

/*--------------------------------------------------------------------------*/

int MMCFMaxMinSolver::solve( void )
{
 if( f_scratch && f_used )
  new_inner();
 f_used = true;

 const int st = f_inner->compute();
 ++f_nlp;
 f_iter += f_inner->get_elapsed_iterations();

 if( ( ( ( st >= kOK ) && ( st < kError ) ) ||
       ( ( f_search == 2 ) && ( st == kLowPrecision ) ) ) &&
     f_inner->has_var_solution() ) {
  f_inner->get_var_solution();
  f_has_x = true;
  }

 if( f_log && ( f_verb > 0 ) && ( f_search < 2 ) )
  *f_log << "MMCFMaxMinSolver: LP " << std::setw( 5 ) << f_nlp
         << " status " << std::setw( 3 ) << st << " t "
         << std::setprecision( 12 ) << - f_inner->get_lb() << " gap "
         << std::setprecision( 3 ) << f_inner->get_ub() - f_inner->get_lb()
         << " free " << f_nfree << std::endl;

 return( st );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::linear_step( void )
{
 f_bound->set_lhs( 0 );

 const int st = solve();
 // a solution short of the required accuracy (e.g., of a bundle that
 // stalls) is used only if the bounds of the inner Solver certify its
 // value: otherwise it may be far from P_i, and freezing at it would make
 // the next LP empty
 if( st == kLowPrecision ) {
  const auto lb = f_inner->get_lb();
  const auto ub = f_inner->get_ub();
  if( ! ( std::isfinite( lb ) && std::isfinite( ub ) &&
          ( ub - lb <= f_lvl_tol * std::max( 1.0 , std::abs( lb ) ) ) ) ) {
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: uncertified level, bounds [" << lb
           << " , " << ub << "]" << std::endl;
   return( false );
   }
  }
 else
  if( ( st < kOK ) || ( st >= kError ) )
   return( false );

 auto cda = dynamic_cast< CDASolver * >( f_inner );
 if( ! cda )
  throw( std::logic_error( "MMCFMaxMinSolver::linear_step: the inner "
                           "Solver gives no dual values" ) );
 if( ! cda->has_dual_solution() )
  return( false );
 cda->get_dual_solution();

 // the value of P_i, a lower bound of -t also for a Lagrangian Solver,
 // whose primal t is a convex combination
 const double t = - f_inner->get_lb();
 v_level.push_back( t );

 // freeze the rows of U with a nonzero dual, or the largest one
 auto freeze = [ & ]( Index h ) {
  const double r = std::min( t , v_dem[ h ] );
  if( f_log && ( f_verb > 1 ) )
   *f_log << "MMCFMaxMinSolver: freeze " << h << " at " << r
          << " dual " << ( *f_rows )[ h ].get_dual() << std::endl;
  v_rate[ h ] = r;
  v_free[ h ] = false;
  --f_nfree;
  set_state( h , v_dem[ h ] + f_dmax , std::max( 0.0 , v_dem[ h ] - r ) );
  };

 Index hmax = Inf< Index >();
 double dmax = -1;
 bool any = false;
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  if( ! v_free[ h ] )
   continue;
  const double d = std::abs( ( *f_rows )[ h ].get_dual() );
  if( d > dmax ) {
   dmax = d;
   hmax = h;
   }
  if( d > f_tol ) {
   freeze( h );
   any = true;
   }
  }
 if( ( ! any ) && ( hmax < v_comm.size() ) )
  freeze( hmax );

 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::search_phase( void )
{
 const Index last = v_dist.size() - 1;

 // the feasibility problem of d: t >= d, the rows of U with D_k < d given
 // D_k, the others back to s_k + t <= D_k; 1 if feasible, 0 if not, -1
 // if the inner Solver fails
 auto probe = [ & ]( double d ) {
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   if( v_free[ h ] ) {
    if( v_dem[ h ] < d )
     set_state( h , v_dem[ h ] + f_dmax , 0 );
    else
     set_state( h , v_dem[ h ] , v_dem[ h ] );
    }
  f_bound->set_lhs( d );
  const int st = solve();
  if( ( st == kInfeasible ) || ( st == kUnbounded ) )
   return( 0 );
  if( ( st < kOK ) || ( st >= kError ) )
   return( -1 );
  // a lower bound above -d proves that t >= d cannot hold
  if( - f_inner->get_lb() < d - f_tol * std::max( 1.0 , d ) )
   return( 0 );
  return( 1 );
  };

 // exponential search from the last feasible index
 Index feas = f_feas;
 Index infeas = f_feas;
 Index diff = 1;
 bool found = false;
 for( ; ; ) {
  infeas = std::min( f_feas + diff , last );
  const int p = probe( v_dist[ infeas ] );
  if( p < 0 )
   return( false );
  if( p == 0 ) {
   found = true;
   break;
   }
  feas = infeas;
  if( infeas >= last )
   break;
  diff *= 2;
  }

 // binary search between the two
 if( found )
  while( infeas - feas > 1 ) {
   const Index cur = ( feas + infeas + 1 ) / 2;
   const int p = probe( v_dist[ cur ] );
   if( p < 0 )
    return( false );
   if( p )
    feas = cur;
   else
    infeas = cur;
   }

 // the rows of U with D_k <= the last feasible demand get D_k, the others
 // are back in U
 const double df = v_dist[ feas ];
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] ) {
   if( ( df > 0 ) && ( v_dem[ h ] <= df ) ) {
    v_rate[ h ] = v_dem[ h ];
    v_free[ h ] = false;
    --f_nfree;
    set_state( h , v_dem[ h ] + f_dmax , 0 );
    }
   else
    set_state( h , v_dem[ h ] , v_dem[ h ] );
   }
 f_bound->set_lhs( 0 );
 f_feas = feas;

 return( true );

 }  // end( MMCFMaxMinSolver::search_phase )

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_deficits( double t )
{
 // the rows of a commodity are contiguous [see build()]
 const Index nn = f_S->get_NNodes();
 std::vector< double > b( nn );
 for( Index h = 0 ; h < v_comm.size() ; ) {
  const Index k = v_comm[ h ];
  std::fill( b.begin() , b.end() , 0 );
  for( ; ( h < v_comm.size() ) && ( v_comm[ h ] == k ) ; ++h ) {
   const double r = v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ];
   b[ v_org[ h ] ] += f_sgn * r;
   b[ v_dst[ h ] ] -= f_sgn * r;
   }

  auto mcf = static_cast< MCFBlock * >( f_S->get_nested_Block( k ) );
  Index i = 0;
  while( ( i < nn ) && ( mcf->get_B( i ) == b[ i ] ) )
   ++i;
  // both Modification [see set_state()]
  if( i < nn )
   mcf->chg_dfcts( Block::MF_dbl_sp( b ) , Block::Range( 0 , nn ) ,
                   eModBlck , eModBlck );
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::read_prices( void )
{
 // mu: the duals of the mutual capacity constraints, which only the
 // original arcs have
 const auto & UT = f_S->get_UTot();
 f_kmu = 0;
 for( Index j = 0 ; j < UT.size() ; ++j )
  if( UT[ j ] < Inf< FNumber >() )
   if( auto c = f_S->get_mutual_constraint( j ) )
    f_kmu += UT[ j ] * std::abs( c->get_dual() );

 // the potentials of the MCFBlock, whose arcs go from the destinations to
 // the origins when f_sgn > 0 [see MMCFBlock::get_slack_copy()]: their
 // difference is at most the distance with lengths mu, and at most 1 along
 // the hub
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  auto mcf = static_cast< MCFBlock * >( f_S->get_nested_Block( v_comm[ h ] ) );
  const double w = f_sgn * ( mcf->get_pi( v_org[ h ] ) -
                             mcf->get_pi( v_dst[ h ] ) );
  v_w[ h ] = ( w > 0 ) ? std::min( 1.0 , w ) : 0;
  }
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::ell( double t , const Vec_double & w , double kmu )
 const
{
 double l = - kmu;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  l += ( v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ] ) * w[ h ];
 return( l );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::nfree_check( Index nfree ) const
{
 if( f_nfree < nfree )
  return( true );

 // no multiplier tells any commodity of U blocked at the level
 if( f_log && ( f_verb > 0 ) )
  *f_log << "MMCFMaxMinSolver: no commodity frozen at level "
         << v_level.back() << std::endl;
 return( false );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::ell_eps( const Vec_double & w , double kmu ) const
{
 // the size of the terms of ell( t ) up to the largest demand
 double s = kmu;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  s += ( v_free[ h ] ? v_dem[ h ] : v_rate[ h ] ) * w[ h ];
 return( 1e-9 * std::max( 1.0 , s ) );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::root( const Vec_double & w , double kmu ) const
{
 // ell( t ) = acc + rem t between two consecutive demands of U
 double acc = - kmu;
 double rem = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] )
   rem += w[ h ];
  else
   acc += v_rate[ h ] * w[ h ];

 double prev = 0;
 for( auto h : v_ord ) {
  if( ! v_free[ h ] )
   continue;
  const double d = v_dem[ h ];
  if( acc + rem * d > ell_eps( w , kmu ) )
   return( rem > 0 ? std::max( prev , - acc / rem ) : prev );
  acc += d * w[ h ];
  rem -= w[ h ];
  prev = d;
  }

 return( Inf< double >() );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::primal_lo( double t )
{
 // rho, the largest ratio between the load of an arc and its capacity
 const auto & UT = f_S->get_UTot();
 const Index nk = f_S->get_NComm();
 f_rho = 1;
 for( Index j = 0 ; j < UT.size() ; ++j ) {
  if( ! ( UT[ j ] < Inf< FNumber >() ) )
   continue;
  double load = 0;
  for( Index k = 0 ; k < nk ; ++k )
   if( auto x = f_S->get_flow_variable( k , j ) )
    load += x->get_value();
  f_rho = std::max( f_rho , load / UT[ j ] );
  }

 // what each pair gets: r_k - v_k, divided by rho, a loss within
 // dblLevelTol counting as none
 double tl = t;
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  const double r = v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ];
  auto x = f_S->get_flow_variable( v_comm[ h ] , v_slack[ h ] );
  const double g = ( r - ( x ? x->get_value() : 0 ) ) / f_rho;
  if( g >= r - f_lvl_tol * std::max( 1.0 , r ) )
   continue;
  if( ! v_free[ h ] )
   return( -Inf< double >() );
  tl = std::min( tl , g );
  }

 return( tl );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::newton_level( void )
{
 // the start: the largest demand of U, or the root of the multipliers of
 // the previous level if lower
 double dU = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] )
   dU = std::max( dU , v_dem[ h ] );

 double t = dU;
 if( f_best ) {
  // a root not above the previous level is the rounding of multipliers
  // that price no commodity of U, which could certify nothing new
  const double r = root( v_wb , f_kmub );
  if( ( r < t ) && ( r > f_tlo + f_lvl_tol * std::max( 1.0 , f_tlo ) ) )
   t = r;
  else
   f_best = false;
  }
 double t_hi = t;
 double t_lo = std::min( f_tlo , t );

 auto cda = dynamic_cast< CDASolver * >( f_inner );
 if( ! cda )
  throw( std::logic_error( "MMCFMaxMinSolver::newton_level: the inner "
                           "Solver gives no dual values" ) );

 for( ; ; ) {
  set_deficits( t );
  // any multipliers give a valid bound, and any primal solution, scaled,
  // a valid level: a step short of the accuracy (as a bundle near t^*,
  // where V( t ) = 0 has no relative accuracy) is used anyway
  const int st = solve();
  const bool used = ( ( st >= kOK ) && ( st < kError ) ) ||
                    ( st == kLowPrecision );
  if( ( ! used ) || ( ! cda->has_dual_solution() ) ) {
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: Newton step at t " << t << " ends with "
           << "status " << st << ( cda->has_dual_solution() ? "" :
                                   ", no dual solution" ) << std::endl;
   return( false );
   }
  cda->get_dual_solution();
  read_prices();

  // ell( t ) > 0 proves t > t^*, and its root is an upper bound
  // (a root below the previous level, which t^* cannot be, is the
  // rounding of multipliers that price nothing of U)
  if( ell( t , v_w , f_kmu ) > ell_eps( v_w , f_kmu ) ) {
   const double r = root( v_w , f_kmu );
   if( ( r < t_hi ) &&
       ( r >= f_tlo - f_lvl_tol * std::max( 1.0 , f_tlo ) ) ) {
    t_hi = r;
    v_wb = v_w;
    f_kmub = f_kmu;
    f_best = true;
    }
   }

  // the primal solution, if any, is a lower bound
  if( f_inner->has_var_solution() )
   t_lo = std::max( t_lo , primal_lo( t ) );
  t_lo = std::min( t_lo , t_hi );

  if( f_log && ( f_verb > 0 ) )
   *f_log << "MMCFMaxMinSolver: Newton " << std::setw( 5 ) << f_nlp
          << " status " << std::setw( 3 ) << st << " t "
          << std::setprecision( 12 ) << t << " V >= " << f_inner->get_lb()
          << " t_hi " << t_hi << " t_lo " << t_lo << " rho "
          << std::setprecision( 6 ) << f_rho << " free " << f_nfree
          << std::endl;

  if( t_hi - t_lo <= f_lvl_tol * std::max( 1.0 , t_lo ) )
   break;

  // no progress: the multipliers of the inner Solver cannot tell t from
  // t^*, and the primal solution cannot certify it
  if( ! ( t_hi < t - 1e-12 * std::max( 1.0 , t ) ) ) {
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: uncertified level, bounds [" << t_lo
           << " , " << t_hi << "]" << std::endl;
   return( false );
   }
  t = t_hi;
  }

 v_level.push_back( t_lo );
 f_tlo = t_lo;

 auto freeze = [ & ]( Index h , double r , double g ) {
  if( f_log && ( f_verb > 1 ) )
   *f_log << "MMCFMaxMinSolver: freeze " << h << " at " << r << " bound "
          << g << std::endl;
  v_rate[ h ] = r;
  v_free[ h ] = false;
  --f_nfree;
  };
 const Index nfree = f_nfree;

 // the commodities of U whose demand is at most t_hi get it, within Delta
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] && ( v_dem[ h ] <= t_hi ) )
   freeze( h , v_dem[ h ] , 0 );
 if( ( ! f_nfree ) || ( ! f_best ) )
  return( nfree_check( nfree ) );

 // the others: sigma_k <= t_lo + ( B - t_lo C ) / w_k with the multipliers
 // of t_hi, B - t_lo C being -ell( t_lo ) >= 0 up to the rounding, and k
 // is frozen at t_lo if this is within dblFreezeTol
 double B = f_kmub;
 double C = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] )
   C += v_wb[ h ];
  else
   B -= v_rate[ h ] * v_wb[ h ];
 const double gap = std::max( B - t_lo * C , 0.0 ) +
                   1e-12 * std::max( 1.0 , f_kmub );

 const double tol = f_tol * std::max( 1.0 , t_lo );
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] && ( v_wb[ h ] > 0 ) && ( gap <= tol * v_wb[ h ] ) )
   freeze( h , t_lo , gap / v_wb[ h ] );

 return( nfree_check( nfree ) );

 }  // end( MMCFMaxMinSolver::newton_level )

/*--------------------------------------------------------------------------*/
/*---------------------- End File MMCFMaxMinSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
