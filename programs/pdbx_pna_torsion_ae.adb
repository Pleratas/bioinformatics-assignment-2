pragma Ada_2022;

with Ada.Command_Line; use Ada.Command_Line;
with Ada.Text_IO; use Ada.Text_IO;
with Ada.Long_Float_Text_IO; use Ada.Long_Float_Text_IO;
with Ada.Numerics; use Ada.Numerics;
with Ada.Numerics.Long_Elementary_Functions;
use Ada.Numerics.Long_Elementary_Functions;
with Ada.Strings.Fixed; use Ada.Strings.Fixed;
with Ada.Exceptions; use Ada.Exceptions;

with PDB_Line_Parser; use PDB_Line_Parser;

procedure Pdbx_Pna_Torsion_AE is

   type Vector_Type is array (1 .. 3) of Long_Float;
   type Angle_Type is new Long_Float;

   Help_Printed, Ambiguous_Option, Unrecognised_Option : exception;

   type Angle_Mode is (Both, Only_Alpha, Only_Epsilon);
   Mode : Angle_Mode := Both;

   Format_Kind : PDB_Format_Variant := PDB;

   procedure Print_Help is
   begin
      Put_Line ("Calculate alpha and epsilon torsion angles from PDB/PDBx input.");
      Put_Line ("Usage:");
      Put_Line ("  pdbx_pna_torsion_ae [OPTIONS] < input.pdb");
      Put_Line ("Options:");
      Put_Line ("  --alpha      calculate only alpha angle");
      Put_Line ("  --epsilon    calculate only epsilon angle");
      Put_Line ("  --help       print this help message");
   end Print_Help;

   function Is_Option (Arg, Option : String) return Boolean is
   begin
      return Index (Option, Arg) = Option'First;
   end Is_Option;

   type Option_Kind is (Opt_None, Opt_Help, Opt_Alpha, Opt_Epsilon);

   type Match_Result is record
      Count : Natural    := 0;
      Kind  : Option_Kind := Opt_None;
   end record;

   function Match_Option (Arg : String) return Match_Result is
      Result : Match_Result;

      procedure Consider (Full_Option : String; Kind : Option_Kind) is
      begin
         if Is_Option (Arg, Full_Option) then
            Result.Count := Result.Count + 1;
            Result.Kind  := Kind;
         end if;
      end Consider;

   begin
      Consider ("--help",    Opt_Help);
      Consider ("--alpha",   Opt_Alpha);
      Consider ("--epsilon", Opt_Epsilon);

      if Result.Count /= 1 then
         Result.Kind := Opt_None;
      end if;

      return Result;
   end Match_Option;

   procedure Process_Options is
      M : Match_Result;
   begin
      for I in 1 .. Argument_Count loop
         declare
            Arg : constant String := Argument (I);
         begin
            if Arg'Length > 1 and then Arg (1 .. 2) = "--" then
               M := Match_Option (Arg);

               if M.Count = 0 then
                  raise Unrecognised_Option with
                    "option """ & Arg & """ is not recognised";

               elsif M.Count > 1 then
                  raise Ambiguous_Option with
                    "option """ & Arg & """ is ambiguous";

               else
                  case M.Kind is
                     when Opt_Help =>
                        Print_Help;
                        raise Help_Printed;

                     when Opt_Alpha =>
                        Mode := Only_Alpha;

                     when Opt_Epsilon =>
                        Mode := Only_Epsilon;

                     when Opt_None =>
                        null;
                  end case;
               end if;
            else
               raise Unrecognised_Option with
                 "file name argument """ & Arg &
                 """ is not supported; use input redirection";
            end if;
         end;
      end loop;
   end Process_Options;

   -- -------------------------------------------------------------------------
   -- Vector algebra

   function "-" (A, B : Vector_Type) return Vector_Type is
   begin
      return (A (1) - B (1), A (2) - B (2), A (3) - B (3));
   end "-";

   function "*" (A, B : Vector_Type) return Long_Float is
   begin
      return A (1) * B (1) + A (2) * B (2) + A (3) * B (3);
   end "*";

   function Cross_Product (A, B : Vector_Type) return Vector_Type is
   begin
      return
        (A (2) * B (3) - A (3) * B (2),
         A (3) * B (1) - A (1) * B (3),
         A (1) * B (2) - A (2) * B (1));
   end Cross_Product;

   function Length (A : Vector_Type) return Long_Float is
   begin
      return Sqrt (A * A);
   end Length;

   function Angle_Between (A, B : Vector_Type) return Angle_Type is
      Cos_Theta : Long_Float;
   begin
      if Length (A) = 0.0 or else Length (B) = 0.0 then
         return 0.0;
      end if;

      Cos_Theta := (A * B) / (Length (A) * Length (B));

      if Cos_Theta > 1.0 then
         Cos_Theta := 1.0;
      elsif Cos_Theta < -1.0 then
         Cos_Theta := -1.0;
      end if;

      return Angle_Type (Arccos (Cos_Theta));
   end Angle_Between;

   type Dihedral_Atom_Set is array (1 .. 4) of PDB_Atom_Type;

   function To_Vector (A : PDB_Atom_Type) return Vector_Type is
   begin
      return (A.X, A.Y, A.Z);
   end To_Vector;

   function Dihedral (D : Dihedral_Atom_Set) return Angle_Type is
      V1    : Vector_Type := To_Vector (D (1));
      V2    : Vector_Type := To_Vector (D (2));
      V3    : Vector_Type := To_Vector (D (3));
      V4    : Vector_Type := To_Vector (D (4));

      B_2_1 : Vector_Type := V1 - V2;
      B_2_3 : Vector_Type := V3 - V2;
      B_3_4 : Vector_Type := V4 - V3;

      N1    : Vector_Type := Cross_Product (B_2_1, B_2_3);
      N2    : Vector_Type := Cross_Product (B_3_4, B_2_3);
      N3    : Vector_Type := Cross_Product (N2, N1);

      Sign  : Long_Float  := (if B_2_3 * N3 > 0.0 then 1.0 else -1.0);
   begin
      return Angle_Type (Sign) * Angle_Between (N1, N2);
   end Dihedral;

   function To_Degrees (A : Angle_Type) return Long_Float is
   begin
      return Long_Float (A) * 180.0 / Pi;
   end To_Degrees;

   -- =========================================================================
   -- Atom definitions for PNA alpha and epsilon torsion angles.
   --
   -- Reference: Jasinski et al. (2018), J. Chem. Theory Comput. 14(7),
   --            3603-3620. DOI: 10.1021/acs.jctc.8b00291
   --
   -- The aeg-PNA backbone bond sequence per repeat unit is:
   --
   --   C'(i-1) -- N(i) -- CA(i) -- C'(i) -- NE(i) -- CB(i) -- CG(i) -- N(i+1)
   --      |    omega  |   alpha  |   beta  |  gamma |  delta | epsilon |  zeta
   --                  ^          ^
   --           around N-CA    around CA-C'
   --
   -- ALPHA is defined as: C'(i-1) - N(i) - CA(i) - C'(i)
   --   Spans two residues: atom C from Prev, then atoms N + CA + C from Curr.
   --   PDB names used:  "C" (prev), "N", "CA", "C" (curr).
   --
   -- EPSILON is defined as: C'(i) - NE(i) - CB(i) - CG(i)
   --   All four atoms are within the current residue; Prev is not used.
   --   PDB names used:  "C", "NE", "CB", "CG" (all from curr).
   --
   -- !!! FIXME !!!
   -- The four-atom sequences above and the PDB atom names for epsilon are
   -- PROVISIONAL.  They are based on a plausible reading of the aeg-PNA
   -- backbone but have NOT been independently cross-checked against Figure 1
   -- (or the equivalent table) of Jasinski 2018.
   --
   -- Before trusting results:
   --   1. Open the paper and confirm the atom sequences for alpha and epsilon.
   --   2. Inspect your actual PNA PDB/PDBx files and verify the exact atom
   --      names used for the aminoethyl-branch atoms.  In some depositions
   --      these are labelled N2/N3/NA, CE/CF, C2/C3, or other scheme-specific
   --      names rather than NE/CB/CG.
   --   3. Update the string literals in Store_If_Needed to match.
   -- =========================================================================

   type Needed_Atom is
     (N_Atom,    -- backbone amide N         PDB name: "N"
      CA_Atom,   -- glycine alpha-carbon      PDB name: "CA"
      C_Atom,    -- backbone carbonyl C       PDB name: "C"
      NE_Atom,   -- aminoethyl branch N  FIXME: verify name ("NE"? "N2"? "NA"?)
      CB_Atom,   -- 1st methylene C      FIXME: verify name ("CB"? "CE"? "C2"?)
      CG_Atom);  -- 2nd methylene C      FIXME: verify name ("CG"? "CF"? "C3"?)

   type Atom_Present_Array is array (Needed_Atom) of Boolean;
   type Atom_Store_Array   is array (Needed_Atom) of PDB_Atom_Type;

   type Residue_Collection is record
      Initialized       : Boolean := False;
      Has_Any_Main_Atom : Boolean := False;
      Chain_Id          : String (1 .. 1) := " ";
      Res_Num           : Integer := 0;
      Present           : Atom_Present_Array := (others => False);
      Stored_Atom       : Atom_Store_Array;
   end record;

   Prev         : Residue_Collection;
   Curr         : Residue_Collection;
   Current_Atom : PDB_Atom_Type;

   procedure Reset (R : in out Residue_Collection) is
   begin
      R.Initialized       := False;
      R.Has_Any_Main_Atom := False;
      R.Chain_Id          := " ";
      R.Res_Num           := 0;
      R.Present           := (others => False);
   end Reset;

   function Trim_Atom_Name (S : String) return String is
   begin
      return Trim (S, Ada.Strings.Both);
   end Trim_Atom_Name;

   procedure Start_Residue
     (R : in out Residue_Collection;
      A : PDB_Atom_Type)
   is
   begin
      Reset (R);
      R.Initialized  := True;
      R.Chain_Id (1) := A.Chain_Id (A.Chain_Id'First);
      R.Res_Num      := A.Residue_Number;
   end Start_Residue;

   function Same_Residue
     (R : Residue_Collection;
      A : PDB_Atom_Type) return Boolean
   is
   begin
      return R.Initialized
        and then R.Chain_Id (1) = A.Chain_Id (A.Chain_Id'First)
        and then R.Res_Num = A.Residue_Number;
   end Same_Residue;

   procedure Store_If_Needed
     (R : in out Residue_Collection;
      A : PDB_Atom_Type)
   is
      Name : constant String := Trim_Atom_Name (A.Atom_Name);
   begin
      if Name = "N" then
         R.Stored_Atom (N_Atom)  := A;
         R.Present (N_Atom)      := True;
         R.Has_Any_Main_Atom     := True;

      elsif Name = "CA" then
         R.Stored_Atom (CA_Atom) := A;
         R.Present (CA_Atom)     := True;
         R.Has_Any_Main_Atom     := True;

      elsif Name = "C" then
         R.Stored_Atom (C_Atom)  := A;
         R.Present (C_Atom)      := True;
         R.Has_Any_Main_Atom     := True;

      -- FIXME: verify the three atom names below against your PNA PDB files.
      elsif Name = "NE" then   -- FIXME: might be "N2", "N3", "NA", etc.
         R.Stored_Atom (NE_Atom) := A;
         R.Present (NE_Atom)     := True;
         R.Has_Any_Main_Atom     := True;

      elsif Name = "CB" then   -- FIXME: might be "CE", "C2", "CM", etc.
         R.Stored_Atom (CB_Atom) := A;
         R.Present (CB_Atom)     := True;
         R.Has_Any_Main_Atom     := True;

      elsif Name = "CG" then   -- FIXME: might be "CF", "C3", "CN", etc.
         R.Stored_Atom (CG_Atom) := A;
         R.Present (CG_Atom)     := True;
         R.Has_Any_Main_Atom     := True;
      end if;
   end Store_If_Needed;

   function Has
     (R : Residue_Collection;
      A : Needed_Atom) return Boolean
   is
   begin
      return R.Present (A);
   end Has;

   procedure Warning_Missing
     (Angle_Name : String;
      R          : Residue_Collection)
   is
   begin
      Put_Line
        (Standard_Error,
         "WARNING: cannot calculate " & Angle_Name &
         " for chain " & R.Chain_Id &
         " residue" & Integer'Image (R.Res_Num) &
         ": required atoms are missing");
   end Warning_Missing;

   procedure Print_Angle
     (Angle_Name : String;
      R          : Residue_Collection;
      D          : Dihedral_Atom_Set)
   is
      Angle_Deg : constant Long_Float := To_Degrees (Dihedral (D));
   begin
      Put (R.Chain_Id);
      Put (" ");
      Put (Integer'Image (R.Res_Num));
      Put (" ");
      Put (Angle_Name);
      Put (" ");
      Put (Angle_Deg, Fore => 4, Aft => 3, Exp => 0);
      New_Line;
   end Print_Angle;

   procedure Calculate_For_Residue
     (Prev : Residue_Collection;
      Curr : Residue_Collection)
   is
      Alpha_Set   : Dihedral_Atom_Set;
      Epsilon_Set : Dihedral_Atom_Set;
   begin
      if not Curr.Initialized then
         return;
      end if;

      if not Curr.Has_Any_Main_Atom then
         return;
      end if;

      -- Alpha: C'(i-1) - N(i) - CA(i) - C'(i)
      -- Torsion around the N-CA bond; requires C from the previous residue.
      -- FIXME: verify this four-atom sequence against Jasinski 2018.
      if Mode = Both or else Mode = Only_Alpha then
         if Prev.Initialized
           and then Prev.Has_Any_Main_Atom
           and then Has (Prev, C_Atom)
           and then Has (Curr, N_Atom)
           and then Has (Curr, CA_Atom)
           and then Has (Curr, C_Atom)
         then
            Alpha_Set :=
              (Prev.Stored_Atom (C_Atom),
               Curr.Stored_Atom (N_Atom),
               Curr.Stored_Atom (CA_Atom),
               Curr.Stored_Atom (C_Atom));

            Print_Angle ("alpha", Curr, Alpha_Set);
         elsif Has (Curr, N_Atom) or else Has (Curr, CA_Atom)
                                  or else Has (Curr, C_Atom)
         then
            Warning_Missing ("alpha", Curr);
         end if;
      end if;

      -- Epsilon: C'(i) - NE(i) - CB(i) - CG(i)
      -- Torsion around the NE-CB bond within the aminoethyl branch.
      -- All four atoms belong to the current residue; Prev is not used.
      -- FIXME: verify this four-atom sequence and the PDB atom names
      --        ("NE", "CB", "CG") against Jasinski 2018 and your PDB files.
      if Mode = Both or else Mode = Only_Epsilon then
         if Has (Curr, C_Atom)
           and then Has (Curr, NE_Atom)
           and then Has (Curr, CB_Atom)
           and then Has (Curr, CG_Atom)
         then
            Epsilon_Set :=
              (Curr.Stored_Atom (C_Atom),
               Curr.Stored_Atom (NE_Atom),
               Curr.Stored_Atom (CB_Atom),
               Curr.Stored_Atom (CG_Atom));

            Print_Angle ("epsilon", Curr, Epsilon_Set);
         elsif Has (Curr, NE_Atom) or else Has (Curr, CB_Atom)
                                    or else Has (Curr, CG_Atom)
         then
            Warning_Missing ("epsilon", Curr);
         end if;
      end if;
   end Calculate_For_Residue;

begin
   Process_Options;

   Put_Line ("# Id: $");
   Put_Line ("# chain residue angle degrees");

   while not End_Of_File loop
      declare
         Line : constant String := Get_Line;
      begin
         case PDB_Line_Format (Line, Format_Kind) is

            when ATOM | HETATM =>
               begin
                  Parse_PDB_Line (Line, Current_Atom, Format_Kind);

                  if not Curr.Initialized then
                     Start_Residue (Curr, Current_Atom);

                  elsif not Same_Residue (Curr, Current_Atom) then
                     Calculate_For_Residue (Prev, Curr);

                     if Curr.Has_Any_Main_Atom then
                        Prev := Curr;
                     else
                        Reset (Prev);
                     end if;

                     Start_Residue (Curr, Current_Atom);
                  end if;

                  Store_If_Needed (Curr, Current_Atom);

               exception
                  when E : others =>
                     Put_Line
                       (Standard_Error,
                        "WARNING: cannot parse atom line: " &
                        Exception_Message (E));
               end;

            when Data =>
               Format_Kind := PDBx;

            when HEADER | CRYST1 =>
               Format_Kind := PDB;

            when PDB_END =>
               Calculate_For_Residue (Prev, Curr);
               Reset (Prev);
               Reset (Curr);

            when others =>
               null;
         end case;
      end;
   end loop;

   Calculate_For_Residue (Prev, Curr);

exception
   when Help_Printed =>
      null;

   when E : Ambiguous_Option =>
      Put_Line (Standard_Error, Exception_Message (E));
      Put_Line (Standard_Error, "Use --help for usage information.");

   when E : Unrecognised_Option =>
      Put_Line (Standard_Error, Exception_Message (E));
      Put_Line (Standard_Error, "Use --help for usage information.");
end Pdbx_Pna_Torsion_AE;