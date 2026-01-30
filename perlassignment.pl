#!/usr/bin/perl

# This hash maps DNA codons to their Amino Acid, including the stop codons, noted through a "_"
my %codon_table = (
    'TCA' => 'S', 'TCC' => 'S', 'TCG' => 'S', 'TCT' => 'S', # Serine
    'TTC' => 'F', 'TTT' => 'F', # Phenylalanine
    'TTA' => 'L', 'TTG' => 'L', # Leucine
    'TAC' => 'Y', 'TAT' => 'Y', # Tyrosine
    'TAA' => '_', 'TAG' => '_', # Stop
    'TGC' => 'C', 'TGT' => 'C', # Cysteine
    'TGA' => '_', 'TGG' => 'W', # Stop / Tryptophan
    'CTA' => 'L', 'CTC' => 'L', 'CTG' => 'L', 'CTT' => 'L', # Leucine
    'CCA' => 'P', 'CCC' => 'P', 'CCG' => 'P', 'CCT' => 'P', # Proline
    'CAC' => 'H', 'CAT' => 'H', # Histidine
    'CAA' => 'Q', 'CAG' => 'Q', # Glutamine
    'CGA' => 'R', 'CGC' => 'R', 'CGG' => 'R', 'CGT' => 'R', # Arginine
    'ATA' => 'I', 'ATC' => 'I', 'ATT' => 'I', # Isoleucine
    'ATG' => 'M', # Methionine (START)
    'ACA' => 'T', 'ACC' => 'T', 'ACG' => 'T', 'ACT' => 'T', # Threonine
    'AAC' => 'N', 'AAT' => 'N', # Asparagine
    'AAA' => 'K', 'AAG' => 'K', # Lysine
    'AGC' => 'S', 'AGT' => 'S', # Serine
    'AGA' => 'R', 'AGG' => 'R', # Arginine
    'GTA' => 'V', 'GTC' => 'V', 'GTG' => 'V', 'GTT' => 'V', # Valine
    'GCA' => 'A', 'GCC' => 'A', 'GCG' => 'A', 'GCT' => 'A', # Alanine
    'GAC' => 'D', 'GAT' => 'D', # Aspartic Acid
    'GAA' => 'E', 'GAG' => 'E', # Glutamic Acid
    'GGA' => 'G', 'GGC' => 'G', 'GGG' => 'G', 'GGT' => 'G', # Glycine
);

# here is a Perl script that runs through each file in the 'YeastGene' folder
# and extracts the sequence, calculates GC content, and prints it out to a new folder

$filecount = 0;
$file_iteration = 0;

mkdir 'ProcessedGenes';

$dir = "YeastGenes"; opendir(DIR,$dir) or die "can't open directory $dir:$!"; print"\n";
open(OUTFILE2, ">myGC+TransLevels.txt") or die "can't open file\n";

#This reads the directory and adds 1 to the filecount each time it loops through
while ($filename = readdir DIR){ # loop through alignment files

  $ORFname = substr($filename, 0, 7);
  print "\nmy ORF name is "."$ORFname\n";
  $filelocation = "./YeastGenes/"."$filename";
  
  if (length $ORFname == 7){
    open(INFILE, $filelocation) or die "Cannot open file";
  }else {next;}
  
  open (OUTFILE, ">"."./ProcessedGenes/"."$filename") || die " could not open output file\n";
  $ORFname = substr($filename, 0, 7);
  
  # getting my RNAseq data
  $fileRNA = "./Yeast_RNAseq/"."Nagalakshmi_2008_5UTRs_V64.gff3";
  open(INFILE2, $fileRNA) or die "Cannot open file";
  @RNAfile = <INFILE2>;

  for (my $i = 0; $i<scalar @RNAfile; $i++){
         my $line = @RNAfile[$i];
         @line_segments = split(/\s+/, $line); # split on whitespace
         $line_segment = @line_segments[8];
         $ORFtest = substr($line_segment, 3, 7);
         
         @transLevel_test = split(";", $line_segment);  #split on semicolon
         $transLevel_test = @transLevel_test[2];
         $transLevel_test = substr($transLevel_test, 25, 5);  # just get numbers

         if($ORFname eq $ORFtest){$transLevel = $transLevel_test;
                print $filename."\t".$ORFname."\t".$ORFtest."\t".$transLevel_test."\n";}
         #alternatively
         if($line =~ m/$ORFname/){$transLevel = $transLevel_test;
                print $filename."\t".$ORFname."\t".$ORFtest."\t".$transLevel_test."\n";
                print OUTFILE2 $filename."\t".$ORFname."\t".$ORFtest."\t".$transLevel_test."\n";
         }
  } # end for loop

  close INFILE2;
  
  # This is used to cut down on some of the extra spaces and characters 
  while(<INFILE>){
    chomp;
    my $totalCount = 0;
    my $CGCount = 0;
    
    # Reads the DNA sequence from the file
    my $DNA = <INFILE>; 
    chomp($DNA); # Clean newline off the DNA sequence

   # print($DNA . "\n");
    print OUTFILE ($DNA . "\n");

    # 1. GC Calculation Loop
    my $position = 0;
    my $DNAsize = length($DNA);
    my $counter = 0;
    while($counter !=  $DNAsize){
      my $base = substr($DNA, $position, 1);
      if($base eq "A" || $base eq "T"  || $base eq "C"  ||  $base eq "G" ){
        $totalCount++;
      }
      if($base eq "G" || $base eq "C"){
        $CGCount++;
      }
      $position++;
      $counter++;
    }

    print "countGC "."$ORFname\t"."$CGCount\n";
    print "countTTL "."$ORFname\t"."$totalCount\n";
    $freqGC = $CGCount/$totalCount;
    print "transLevel and freqGC "."$ORFname\t"."$transLevel\t"."$freqGC\n";
    
    print OUTFILE "countGC "."$ORFname\t"."$CGCount\n";
    print OUTFILE "countTTL "."$ORFname\t"."$totalCount\n";
    print OUTFILE "freqGC "."$ORFname\t"."$freqGC\n";
    print OUTFILE "transLevel "."$ORFname\t"."$transLevel\n";

    # Getting proteins from exon sequences
    print OUTFILE "\n--- PROTEIN ANALYSIS ---\n";
    
    # Iterate through the sequence finding pattern: ATG + (codons) + Stop
    while ($DNA =~ /(ATG(?:.{3})*?(?:TAA|TAG|TGA))/g) {
        #variable for the DNA of the exon that will be printed
        my $exon_dna = $1;
        #variable that will later contain the complete protein sequence
        my $protein_seq = "";

        # Translation Loop: Read exon in chunks of 3
        for (my $i = 0; $i < length($exon_dna) - 2; $i += 3) {
            my $codon = substr($exon_dna, $i, 3); #get a chunk of 3 amino acids for a codon
            my $amino_acid = $codon_table{$codon} // "X"; #Get the amino acid identity of the codon, Default to X if error
            $protein_seq .= $amino_acid; #Concatinate the amino acid sting into a protein sequence
        }

        # Print to screen
       # print "\nExon Found: $exon_dna\n";
        print "Protein:    $protein_seq\n";

        # Print to file
        print OUTFILE "ExonDNA: $exon_dna\n";
        print OUTFILE "Protein: $protein_seq\n";
    }
    # ---------------------------------------------

    print "\n\n";
    close OUTFILE;
    close INFILE;
  }

} # end while loop
print "end program\n";
close OUTFILE2;
exit;