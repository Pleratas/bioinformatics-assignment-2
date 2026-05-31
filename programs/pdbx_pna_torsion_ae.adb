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

   type FF_Kind_Type is (Amber, CHARMM);
   FF_Kind : FF_Kind_Type := Amber;

   procedure Print_Help is
   begin
      Put_Line ("Calculate alpha and epsilon torsion angles from PDB/PDBx input.");
      Put_Line ("Usage:");
      Put_Line ("  pdbx_pna_torsion_ae [OPTIONS] [FILE... | -]");
      Put_Line ("  With no FILE arguments, reads from standard input.");
      Put_Line ("  Use - to read from standard input within a file list.");
      Put_Line ("Options:");
      Put_Line ("  --alpha      calculate only alpha angle");
      Put_Line ("  --epsilon    calculate only epsilon angle");
      Put_Line ("  --amber      use Amber force-field naming (default)");
      Put_Line ("  --charmm     use CHARMM force-field naming");
      Put_Line ("  --help       print this help message");
   end Print_Help;

   function Is_Option (Arg, Option : String) return Boolean is
   begin
      return Index (Option, Arg) = Option'First;
   end Is_Option;

   type Option_Kind is
     (Opt_None, Opt_Help, Opt_Alpha, Opt_Epsilon, Opt_Amber, Opt_Charmm);

   type Match_Result is record
      Count : Natural     := 0;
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
      Consider ("--amber",   Opt_Amber);
      Consider ("--charmm",  Opt_Charmm);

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
            if Arg'Length >= 2 and then Arg (1 .. 2) = "--" then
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

                     when Opt_Amber =>
                        FF_Kind := Amber;

                     when Opt_Charmm =>
                        FF_Kind := CHARMM;

                     when Opt_None =>
                        null;
                  end case;
               end if;
               -- Non-"--" arguments (file paths, "-") are handled in the
               -- main sequence; Process_Options silently skips them.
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
   -- PNA backbone atom definitions for alpha and epsilon torsion angles.
   --
   -- Reference: Jasinski et al. (2018), J. Chem. Theory Comput. 14(7),
   --            3603-3620. DOI: 10.1021/acs.jctc.8b00291
   --
   -- Torsion angle definitions from Table 2 of the paper:
   --
   --   Force field   alpha              epsilon
   --   ----------    ----------------   --------------------
   --   Amber         C*  - N1* - C2* - C3*
   --                 N4* - C5* - C*  - N1*
   --   CHARMM        C   - N   - C6' - C5'
   --                 N2' - C2' - C   - N
   --
   -- The Needed_Atom enumeration names backbone positions, not atom names.
   -- The mapping from position to literal PDB atom name differs per force
   -- field and is resolved at run time in Store_If_Needed:
   --
   --   Position       --amber PDB name   --charmm PDB name
   --   -----------    ---------------    -----------------
   --   C_Prime_Atom   "C'" or "C"        "C"
   --   N1_Prime_Atom  "N1'" or "N"       "N"
   --   C2_Prime_Atom  "C2'"              "C6'"
   --   C3_Prime_Atom  "C3'"              "C5'"
   --   N4_Prime_Atom  "N4'"              "N2'"
   --   C5_Prime_Atom  "C5'"              "C2'"
   --
   -- The torsion definitions (which positions are combined) are the same
   -- regardless of force field:
   --   alpha   = C_Prime - N1_Prime - C2_Prime - C3_Prime   (all in Curr)
   --   epsilon = N4_Prime - C5_Prime - C_Prime - N1_Prime   (Prev + Curr)
   --
   -- Epsilon spans two residues and is attributed to Prev when printed.
   -- Epsilon for the last residue in a chain cannot be calculated (no
   -- following residue to supply N1_Prime).
   -- =========================================================================

   type Needed_Atom is
     (C_Prime_Atom,    -- amber: "C'" or "C"  /  charmm: "C"
      N1_Prime_Atom,   -- amber: "N1'" or "N" /  charmm: "N"
      C2_Prime_Atom,   -- amber: "C2'"        /  charmm: "C6'"
      C3_Prime_Atom,   -- amber: "C3'"        /  charmm: "C5'"
      N4_Prime_Atom,   -- amber: "N4'"        /  charmm: "N2'"
      C5_Prime_Atom);  -- amber: "C5'"        /  charmm: "C2'"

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

      procedure Store (Pos : Needed_Atom) is
      begin
         R.Stored_Atom (Pos) := A;
         R.Present (Pos)     := True;
         R.Has_Any_Main_Atom := True;
      end Store;

   begin
      case FF_Kind is

         when Amber =>
            -- Atom names verified against 1HZS.pdb.
            -- "C'" and "C" both appear for the carbonyl carbon across
            -- different PNA depositions; likewise "N1'" and "N".
            if Name = "C'" or else Name = "C" then
               Store (C_Prime_Atom);
            elsif Name = "N1'" or else Name = "N" then
               Store (N1_Prime_Atom);
            elsif Name = "C2'" then
               Store (C2_Prime_Atom);
            elsif Name = "C3'" then
               Store (C3_Prime_Atom);
            elsif Name = "N4'" then
               Store (N4_Prime_Atom);
            elsif Name = "C5'" then
               Store (C5_Prime_Atom);
            end if;

         when CHARMM =>
            -- Atom names taken literally from Jasinski (2018) Table 2,
            -- CHARMM column.  Note that "C2'" in CHARMM maps to the
            -- C5_Prime backbone position (Amber C5*), not C2_Prime.
            if Name = "C" then
               Store (C_Prime_Atom);
            elsif Name = "N" then
               Store (N1_Prime_Atom);
            elsif Name = "C6'" then
               Store (C2_Prime_Atom);
            elsif Name = "C5'" then
               Store (C3_Prime_Atom);
            elsif Name = "N2'" then
               Store (N4_Prime_Atom);
            elsif Name = "C2'" then
               Store (C5_Prime_Atom);
            end if;

      end case;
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

      -- Alpha: C'(i) - N1'(i) - C2'(i) - C3'(i)
      -- All four atoms are within the current residue; Prev is not used.
      if Mode = Both or else Mode = Only_Alpha then
         if Has (Curr, C_Prime_Atom)
           and then Has (Curr, N1_Prime_Atom)
           and then Has (Curr, C2_Prime_Atom)
           and then Has (Curr, C3_Prime_Atom)
         then
            Alpha_Set :=
              (Curr.Stored_Atom (C_Prime_Atom),
               Curr.Stored_Atom (N1_Prime_Atom),
               Curr.Stored_Atom (C2_Prime_Atom),
               Curr.Stored_Atom (C3_Prime_Atom));

            Print_Angle ("alpha", Curr, Alpha_Set);
         elsif Has (Curr, C_Prime_Atom)   or else Has (Curr, N1_Prime_Atom)
           or else Has (Curr, C2_Prime_Atom) or else Has (Curr, C3_Prime_Atom)
         then
            Warning_Missing ("alpha", Curr);
         end if;
      end if;

      -- Epsilon: N4'(i) - C5'(i) - C'(i) - N1'(i+1)
      -- Three atoms from Prev, N1' from Curr; result is attributed to Prev.
      if Mode = Both or else Mode = Only_Epsilon then
         if Prev.Initialized
           and then Prev.Has_Any_Main_Atom
           and then Has (Prev, N4_Prime_Atom)
           and then Has (Prev, C5_Prime_Atom)
           and then Has (Prev, C_Prime_Atom)
           and then Has (Curr, N1_Prime_Atom)
         then
            Epsilon_Set :=
              (Prev.Stored_Atom (N4_Prime_Atom),
               Prev.Stored_Atom (C5_Prime_Atom),
               Prev.Stored_Atom (C_Prime_Atom),
               Curr.Stored_Atom (N1_Prime_Atom));

            Print_Angle ("epsilon", Prev, Epsilon_Set);
         elsif Prev.Initialized
           and then (Has (Prev, N4_Prime_Atom) or else Has (Prev, C5_Prime_Atom)
                     or else Has (Prev, C_Prime_Atom))
         then
            Warning_Missing ("epsilon", Prev);
         end if;
      end if;
   end Calculate_For_Residue;

   -- Process a single input stream (file or stdin).
   -- State (Prev, Curr, format detection) is local to each call so that
   -- multiple files are processed independently.
   procedure Process_Stream (File : File_Type) is
      Prev         : Residue_Collection;
      Curr         : Residue_Collection;
      Current_Atom : PDB_Atom_Type;
      Format_Kind  : PDB_Format_Variant := PDB;
   begin
      Reset (Prev);
      Reset (Curr);
      
      while not End_Of_File (File) loop
         declare
            Line : constant String := Get_Line (File);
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
   end Process_Stream;

begin
   Process_Options;

   Put_Line ("# Id: $");
   Put_Line ("# chain residue angle degrees");

   declare
      Has_File_Args : Boolean := False;
   begin
      -- Determine whether any non-option arguments (file paths, "-") were
      -- given.  Options start with "--"; everything else is a file argument.
      for I in 1 .. Argument_Count loop
         declare
            Arg : constant String := Argument (I);
         begin
            if not (Arg'Length >= 2 and then Arg (1 .. 2) = "--") then
               Has_File_Args := True;
               exit;
            end if;
         end;
      end loop;

      if not Has_File_Args then
         -- No file arguments: read from standard input.
         Process_Stream (Standard_Input);
      else
         -- Process each file argument in order; "-" means standard input.
         for I in 1 .. Argument_Count loop
            declare
               Arg : constant String := Argument (I);
            begin
               if Arg'Length >= 2 and then Arg (1 .. 2) = "--" then
                  null;  -- option already handled by Process_Options

               elsif Arg = "-" then
                  Process_Stream (Standard_Input);

               else
                  declare
                     File : File_Type;
                  begin
                     Open (File, In_File, Arg);
                     Process_Stream (File);
                     Close (File);
                  exception
                     when Name_Error =>
                        Put_Line
                          (Standard_Error,
                           "ERROR: cannot open file """ & Arg & """");
                  end;
               end if;
            end;
         end loop;
      end if;
   end;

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