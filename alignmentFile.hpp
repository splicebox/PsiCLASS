// Open and read SAM/BAM/CRAM files with htslib.

#ifndef _LSONG_ALIGNMENT_FILE_HEADER
#define _LSONG_ALIGNMENT_FILE_HEADER

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <errno.h>
#include <pthread.h>
#include <sys/resource.h>
#include <string>
#include <vector>

#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/cram.h>
#include <htslib/faidx.h>

// The path to the reference fasta file for CRAM. Empty if the user did not give one.
inline std::string &CramReference()
{
	static std::string reference ;
	return reference ;
}

// Shared CRAM reference cache so programs that open many samples at once (e.g. classes)
// load one copy of the reference and use one reference FD when chromosome orders match.
struct SharedCramRefState
{
	pthread_mutex_t lock ;
	refs_t *refs ;
	int activeHandles ;
	std::vector<std::string> chromNames ;

	SharedCramRefState() : refs( NULL ), activeHandles( 0 )
	{
		pthread_mutex_init( &lock, NULL ) ;
	}
} ;

inline SharedCramRefState &SharedCramRef()
{
	static SharedCramRefState state ;
	return state ;
}

inline bool MatchesChromOrder( sam_hdr_t *header, const std::vector<std::string> &names )
{
	int n = sam_hdr_nref( header ) ;
	if ( n != (int)names.size() )
		return false ;
	for ( int i = 0 ; i < n ; ++i )
	{
		if ( names[i] != sam_hdr_tid2name( header, i ) )
			return false ;
	}
	return true ;
}

// Create the .fai (and .gzi for bgzipped fasta) if missing. Several programs may start at the
// same time, so write to temporary files and move them into place.
inline void IndexReference( const std::string &fasta )
{
	std::string fai = fasta + ".fai" ;
	std::string gzi = fasta + ".gzi" ; // only for a bgzip compressed fasta file.
	bool needGzi = false ;
	htsFile *rfp = hts_open( fasta.c_str(), "r" ) ;
	if ( rfp != NULL )
	{
		needGzi = ( hts_get_format( rfp )->compression == bgzf ) ;
		hts_close( rfp ) ;
	}
	if ( access( fai.c_str(), R_OK ) == 0 && ( !needGzi || access( gzi.c_str(), R_OK ) == 0 ) )
		return ;

	char suffix[64] ;
	snprintf( suffix, sizeof( suffix ), ".tmp%d", (int)getpid() ) ;
	std::string tmpFai = fai + suffix ;
	std::string tmpGzi = gzi + suffix ;
	bool success = ( fai_build3( fasta.c_str(), tmpFai.c_str(), tmpGzi.c_str() ) == 0 ) ;
	if ( success && access( tmpGzi.c_str(), F_OK ) == 0 )
		success = ( rename( tmpGzi.c_str(), gzi.c_str() ) == 0 ) ;
	if ( success )
		success = ( rename( tmpFai.c_str(), fai.c_str() ) == 0 ) ;
	if ( !success )
	{
		unlink( tmpFai.c_str() ) ;
		unlink( tmpGzi.c_str() ) ;
		fprintf( stderr, "Error: can not create the index %s. Check the reference, or create the index with \"samtools faidx\".\n", fai.c_str() ) ;
		exit( 1 ) ;
	}
}

// Set the reference for CRAM files. Call this before opening any file.
inline void SetCramReference( const char *fasta )
{
	if ( access( fasta, R_OK ) != 0 )
	{
		fprintf( stderr, "Error: can not read the reference %s.\n", fasta ) ;
		exit( 1 ) ;
	}
	CramReference() = fasta ;
}

// Allow this program to have cnt files open at the same time, as far as the system permits.
inline void AllowOpenFiles( int cnt )
{
	struct rlimit limit ;
	if ( getrlimit( RLIMIT_NOFILE, &limit ) != 0 || limit.rlim_cur >= (rlim_t)cnt )
		return ;
	limit.rlim_cur = ( limit.rlim_max < (rlim_t)cnt ) ? limit.rlim_max : (rlim_t)cnt ;
	setrlimit( RLIMIT_NOFILE, &limit ) ; // if this fails, opening a file reports the error.
}

inline const char *OpenFilesHint( int error )
{
	return ( error == EMFILE ) ? " Too many files are open, raise the limit with \"ulimit -n\"." : "" ;
}

// Open a SAM/BAM/CRAM file and read its header. The format is decided by the content of the file.
// Exit if the file can not be used.
inline samFile *OpenAlignmentFile( const char *fileName, sam_hdr_t **header )
{
	errno = 0 ;
	samFile *fp = sam_open( fileName, "r" ) ;
	if ( fp == NULL )
	{
		fprintf( stderr, "Error: can not open %s.%s\n", fileName, OpenFilesHint( errno ) ) ;
		exit( 1 ) ;
	}
	enum htsExactFormat format = hts_get_format( fp )->format ;
	if ( ( format != sam && format != bam && format != cram ) || ( *header = sam_hdr_read( fp ) ) == NULL )
	{
		fprintf( stderr, "Error: %s is not a valid SAM, BAM or CRAM file.\n", fileName ) ;
		exit( 1 ) ;
	}
	if ( hts_check_EOF( fp ) == 0 )
	{
		fprintf( stderr, "Error: %s is truncated.\n", fileName ) ;
		exit( 1 ) ;
	}

	// Share a single reference handle across CRAM files whose @SQ chromosome order matches
	// (htslib indexes a shared refs_t by the chromosome order of the file that created it).
	// Files with a different chromosome list/order get their own reference handle.
	if ( format == cram && CramReference() != "" )
	{
		SharedCramRefState &shared = SharedCramRef() ;
		pthread_mutex_lock( &shared.lock ) ;
		int ret ;
		if ( shared.refs != NULL && MatchesChromOrder( *header, shared.chromNames ) )
		{
			errno = 0 ;
			ret = hts_set_opt( fp, CRAM_OPT_SHARED_REF, shared.refs ) ;
			if ( ret == 0 )
				++shared.activeHandles ;
		}
		else
		{
			IndexReference( CramReference() ) ;
			errno = 0 ;
			ret = hts_set_opt( fp, CRAM_OPT_REFERENCE, CramReference().c_str() ) ;
			if ( ret == 0 && shared.refs == NULL )
			{
				refs_t *refs = cram_get_refs( fp ) ;
				if ( refs != NULL )
				{
					// Mark the first handle as shared so htslib uses reference-counted locking.
					hts_set_opt( fp, CRAM_OPT_SHARED_REF, refs ) ;
					shared.refs = refs ;
					shared.activeHandles = 1 ;
					int n = sam_hdr_nref( *header ) ;
					shared.chromNames.clear() ;
					shared.chromNames.reserve( n ) ;
					for ( int i = 0 ; i < n ; ++i )
						shared.chromNames.push_back( sam_hdr_tid2name( *header, i ) ) ;
				}
			}
		}
		int savedErrno = errno ;
		pthread_mutex_unlock( &shared.lock ) ;
		if ( ret != 0 )
		{
			fprintf( stderr, "Error: can not use the reference %s for %s.%s\n", CramReference().c_str(), fileName, OpenFilesHint( savedErrno ) ) ;
			exit( 1 ) ;
		}
	}
	return fp ;
}

// Return false at the end of the file. Exit if the file can not be read, so that no reads get lost silently.
inline bool ReadAlignment( samFile *fp, sam_hdr_t *header, bam1_t *b, const char *fileName )
{
	int ret = sam_read1( fp, header, b ) ;
	if ( ret >= 0 )
		return true ;
	if ( ret == -1 )
		return false ;

	if ( hts_get_format( fp )->format == cram )
		fprintf( stderr, "Error: can not read the alignments in %s. The file is damaged or has an invalid alignment, or its reference is missing or wrong (see option --ref).\n", fileName ) ;
	else
		fprintf( stderr, "Error: can not read the alignments in %s. The file is truncated or damaged, or has an invalid alignment.\n", fileName ) ;
	exit( 1 ) ;
}

inline void CloseAlignmentFile( samFile *fp, sam_hdr_t *header )
{
	if ( fp != NULL && hts_get_format( fp )->format == cram )
	{
		SharedCramRefState &shared = SharedCramRef() ;
		pthread_mutex_lock( &shared.lock ) ;
		bool usesShared = ( shared.refs != NULL && cram_get_refs( fp ) == shared.refs ) ;
		sam_hdr_destroy( header ) ;
		sam_close( fp ) ;
		if ( usesShared )
		{
			--shared.activeHandles ;
			if ( shared.activeHandles <= 0 )
			{
				shared.refs = NULL ;
				shared.activeHandles = 0 ;
				shared.chromNames.clear() ;
			}
		}
		pthread_mutex_unlock( &shared.lock ) ;
		return ;
	}
	sam_hdr_destroy( header ) ;
	sam_close( fp ) ;
}
#endif
