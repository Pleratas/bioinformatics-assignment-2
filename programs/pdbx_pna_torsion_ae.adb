with Ada.Text_Io; use Ada.Text_Io;
with Ada.Long_Float_Text_Io; use Ada.Long_Float_Text_Io;

with Pdb_Line_Parser; use Pdb_Line_Parser;

procedure Pdbx_Pna_Torsion_ae is
   
   -- Program that reads in a PDB or PDBx data stream and calculates
   -- dihedral angles.
   
   -- -------------------------------------------------------------------------
   -- Vector algebra stuff:
   
   type Vector_Type is array (1 .. 3) of Long_Float;
   
   -- Dot product:
   function "*" (A, B : Vector_Type) return Long_Float is
   begin
      return A(1)*B(1) + A(2)*B(2) + A(3)*B(3) ;
   end;
   
   -- Cross product:
   function Cross (A, B : Vector_Type) return Vector_Type is
      C : Vector_Type;
   begin
      C(1) := A(2) * B(3) - A(3) * B(2);
      C(2) := A(3) * B(1) - A(1) * B(3);
      C(3) := A(1) * B(2) - A(2) * B(1);
      return C;
   end;
   
   -- -------------------------------------------------------------------------
   -- PDB atom reader:
   
   type Atom_Array_Type is array (1 .. 4) of Pdb_Atom_Type;
   
   Atoms   : Atom_Array_Type;
   N_Atoms : Natural := 0; -- Number of atoms in "Atoms"
   
   procedure Put_Xyz (A : Pdb_Atom_Type) is
   begin
      Put (A.Atom_Name);
      Put (" ");
      Put (A.X, 3, 3, 0);
      Put (" ");
      Put (A.Y, 3, 3, 0);
      Put (" ");
      Put (A.Z, 3, 3, 0);
      New_Line;
   end;
   
   Format_Kind : constant Pdb_Format_Variant := PDB;
   
begin
   while not End_Of_File loop
      declare
         Line : String := Get_Line;
      begin
         case Pdb_Line_Format (Line, Format_Kind) is
            
            when ATOM | HETATM => 
               if N_Atoms < Atoms'Last then
                  N_Atoms := N_Atoms + 1;
               else
                  pragma Warnings
                    (
                     Off, """Atoms"" may be referenced before it has a value",
                     Reason => "The Atoms variable will only be 'shifted' " &
                               "when it is completely filled."
                    );
                  Atoms (Atoms'First .. Atoms'Last - 1) :=
                    Atoms (Atoms'First + 1 .. Atoms'Last);
               end if;
               
               Parse_Pdb_Line (Line, Atoms (N_Atoms), Format_Kind);
               Put_Xyz (Atoms (N_Atoms));
               
            when others =>
               null;
               
         end case;
      end;
   end loop;
end;