=head1 LICENSE

Copyright [1999-2015] Wellcome Trust Sanger Institute and the EMBL-European Bioinformatics Institute
Copyright [2016-2026] EMBL-European Bioinformatics Institute

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

     http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

=head1 CONTACT

 Ensembl <http://www.ensembl.org/info/about/contact/index.html>
    
=cut

=head1 NAME

 ProteinSeqs

=head1 SYNOPSIS

 mv ProteinSeqs.pm ~/.vep/Plugins
 ./vep -i variations.vcf --plugin ProteinSeqs,reference.fa,mutated.fa
 ./vep -i variations.vcf --plugin ProteinSeqs,reference=reference.fa,mutated=mutated.fa

=head1 DESCRIPTION

 This is a plugin for the Ensembl Variant Effect Predictor (VEP) that
 prints out the reference and mutated protein sequences of any
 proteins found with non-synonymous mutations in the input file. 

 You should supply the name of file where you want to store the
 reference protein sequences as the first argument, and a file to
 store the mutated sequences as the second argument.

 Note that, for simplicity, where stop codons are gained the plugin 
 simply substitutes a '*' into the sequence and does not truncate the 
 protein. Where a stop codon is lost any new amino acids encoded by the 
 mutation are appended to the sequence, but the plugin does not attempt 
 to translate until the next downstream stop codon. Also, the protein
 sequence resulting from each mutation is printed separately, no attempt
 is made to apply multiple mutations to the same protein.

=cut

package ProteinSeqs;

use strict;
use warnings;

use base qw(Bio::EnsEMBL::Variation::Utils::BaseVepPlugin);

sub version {
    return '2.4';
}

sub feature_types {
    return ['Transcript'];
}

sub new {
    my $class = shift;

    my $self = $class->SUPER::new(@_);

    if($self->{config}->{fork}) {
      print STDERR "WARNING: Plugin ProteinSeqs is disabling forking\n" unless $self->{config}->{quiet};
      delete($self->{config}->{fork});
    }

    # use some default file names if none are supplied
    my $params = $self->params_to_hash();
    my $ref_file;
    my $mut_file;

    if (!%{$params}){
      $ref_file = $self->params->[0] || 'reference.fa';
      $mut_file = $self->params->[1] || 'mutated.fa';
    } else {
        $ref_file = $params->{reference} if (defined ($params->{reference}));
        $mut_file = $params->{mutated} if (defined($params->{mutated}));
    }


    open $self->{ref_file}, ">$ref_file" or die "Failed to open $ref_file";
    open $self->{mut_file}, ">$mut_file" or die "Failed to open $mut_file";

    return $self;
}

sub run {
    my ($self, $tva, $line_hash) = @_;

    return {} if grep { $_->SO_term eq 'frameshift_variant' } @{$tva->get_all_OverlapConsequences};
    return {} unless ref($line_hash) eq 'HASH';

    # OutputFactory creates the Amino_acids and Protein_position fields before calculating HGVSp.  
    # HGVSp applies 3' shifting and mutates the TVA's peptide and coordinate
    # caches, so using the TVA here can splice a different local allele into
    # the reference protein.
    my $amino_acids = $line_hash->{Amino_acids};
    my $protein_position = $line_hash->{Protein_position};
    return {} unless defined($amino_acids) && defined($protein_position);

    my ($ref_aa, $mut_aa) = split('/', $amino_acids, 2);
    # For a synonymous mutation, only $ref_aa would be defined.
    $mut_aa = $ref_aa unless defined($mut_aa);
    return {} unless defined($mut_aa) && length($mut_aa);

    # Remove an optional total protein length
    $protein_position =~ s{/\d+$}{};
    # Parse a single residue or a residue range. The regex matches and captures either
    # a single integer (407) or a range (407-409)
    my ($position_start, $position_end) = $protein_position =~ /^(\d+)(?:-(\d+))?$/;
    return {} unless defined($position_start);

    my ($tl_start, $tl_end) = ($position_start, $position_end);
    if($ref_aa eq '-') {
        # VEP reports a pure insertion as the two residues it lies between,
        # for example Protein_position=404-405 and Amino_acids=-/E.
        return {} unless defined($tl_end) && $tl_end == $tl_start + 1;
        ($tl_start, $tl_end) = ($tl_end, $tl_start);
    }
    else {
        $tl_end = $tl_start unless defined($tl_end);
    }

    # Get the reference sequence before the fallback HGVSp calculation, which
    # may mutate the TVA state when HGVSp was not requested in VEP output.
    my $ref_seq = $tva->transcript_variation->_peptide;
    return {} unless defined($ref_seq);

    # Preserve the historical treatment of represented deletions.
    $mut_aa =~ s/-//g unless grep { $_->SO_term eq 'stop_lost' } @{$tva->get_all_OverlapConsequences};

    # The output hash already contains HGVSp when VEP was run with --hgvs.
    # Otherwise calculate it only after the sequence-splicing values above
    # have been captured, and use the result only once.
    my $hgvsp = $line_hash->{HGVSp};
    $hgvsp = $tva->hgvs_protein unless defined($hgvsp) && length($hgvsp);
    return {} unless defined($hgvsp) && length($hgvsp);
    $hgvsp =~ s/%3D/=/gi;

    # Splice the mutant peptide sequence into the reference sequence.
    my $mut_seq = $ref_seq;
    substr($mut_seq, $tl_start-1, $tl_end - $tl_start + 1) = $mut_aa;

    # Print our reference and mutant sequences.
    my $translation_id = $tva->transcript->translation->stable_id;

    # Only print the reference sequence if we haven't printed it yet.
    $self->print_fasta($ref_seq, $translation_id, $self->{ref_file}) unless $self->{printed_ref}->{$translation_id}++;

    # Always print the mutated sequence as each variant may have a different
    # consequence.
    $self->print_fasta($mut_seq, $hgvsp, $self->{mut_file});

    # return an empty hashref because we don't want to add 
    # anything to the VEP output file
    return {};
}

sub print_fasta {
    my ($self, $peptide, $id, $fh) = @_;

    # break the sequence into 80 characters per line
    
    $peptide =~ s/(.{80})/$1\n/g;
    
    # get rid of any trailing newline
    
    chomp $peptide;

    # print the sequence

    print $fh ">$id\n$peptide\n";
}

sub STORABLE_freeze {
    my ($self, $cloning) = @_;
    return if $cloning;
    
    close $self->{ref_file};
    close $self->{mut_file};
    
    delete $self->{ref_file};
    delete $self->{ref_file};
}

sub STORABLE_thaw {
    my ($self, $cloning) = @_;
    return if $cloning;

    my $ref_file = $self->params->[0] || 'reference.fa';
    my $mut_file = $self->params->[1] || 'mutated.fa';

    open $self->{ref_file}, ">>$ref_file" or die "Failed to open $ref_file";
    open $self->{mut_file}, ">>$mut_file" or die "Failed to open $mut_file";
}

1;
